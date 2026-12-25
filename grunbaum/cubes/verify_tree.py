"""Independent verifier of the cover-tree certificates (*.cert) for the Gruenbaum problem on {0,1}^n.

It shares no code with the search engine. For every lens (k, m) it rebuilds the lens from the definition, replays the
closure rules on Python integers used as bit sets, checks every cover in integer arithmetic, computes the orbits by
closing under the generating transpositions, and checks that every branching is exhaustive.

What a verified directory proves. Fix n, C and the kind of balls. Let V be a subset of {0,1}^n of Hamming diameter
k >= 1. V lies in an inclusion-maximal set V* of diameter k. Let s in V* have the least eccentricity m in V*; then
ceil(k/2) <= m <= k. An isometry maps s to 0 and a point of V* at distance m from s to t = 1^m 0^(n-m). So V* contains
0 and t, lies in L(k, m) = {v : |v| <= m, |v xor t| <= k}, is maximal, and every point of V* has a partner in V* at
distance >= m. If the tree of every (k, m) is verified, V* (hence V) is covered by C balls of diameter sqrt(k).

Node = (S, A): all such V* with S <= V* <= A. Checked for every node:
  rules   the closure R1-R4 is recomputed; a node closed by it needs no record;
  'c'     at most C centres a/D; W = points of A not covered (4 |D x - a|^2 < k D^2 for open balls, <= for closed);
          W must miss B (the points every V* of the node contains); W empty: the node is closed;
  'e'     v in B; H = points of A at distance >= m from v; H must miss B;
  'm'     x outside A, compatible with all of B; H = points of A at distance > k from x;
  children: A must be invariant under the coordinate permutations fixing S (at the root with m = k also under
          x -> x xor t); the orbits of the listed representatives must contain W (resp. H); child i adds
          representative i to S and removes the orbits of the representatives 1..i-1 from A.

usage: python3 -I verify_tree.py DIR [n C open|closed]      (with n C mode: also check that all lenses are present)
"""
import glob
import os
import sys
import time

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
VAL = {c: i for i, c in enumerate(DIGITS)}


class Bad(Exception):
    pass


def bits_of(x):
    while x:
        low = x & -x
        yield low.bit_length() - 1
        x ^= low


def verify_file(path):
    head, rec = None, {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if head is None:
                    head = dict(t.split("=") for t in line[1:].split())
                continue
            p, kind, data, reps = line.split()
            if p in rec:
                raise Bad(f"duplicate record {p}")
            rec[p] = (kind, data, [] if reps == "-" else [int(r) for r in reps.split(",")])
    n, k, m, C, D = (int(head[x]) for x in ("n", "k", "m", "C", "D"))
    if head["amax"] != "1" or head["mode"] not in ("open", "closed"):
        raise Bad("header")
    is_open = head["mode"] == "open"
    size, t = 1 << n, (1 << m) - 1
    if not (k + 1) // 2 <= m <= k <= n or head["S0"] != f"0,{t}":
        raise Bad("header: k, m, S0")
    sw = int(head["sw"])
    if sw and not (m == k and sw == t):
        raise Bad("header: sw")
    full = (1 << size) - 1
    weight = [bin(x).count("1") for x in range(size)]
    far_k = [sum(1 << y for y in range(size) if weight[x ^ y] > k) for x in range(size)]
    far_m = [sum(1 << y for y in range(size) if weight[x ^ y] >= m) for x in range(size)]
    lens = sum(1 << x for x in range(size) if weight[x] <= m and weight[x ^ t] <= k)

    def swap_bits(x, i, j):
        return x ^ ((1 << i) | (1 << j)) if (x >> i ^ x >> j) & 1 else x

    def covered(data):
        a = [VAL[c] for c in data]
        if len(a) % n or len(a) > C * n or max(a) > D:
            raise Bad("centres")
        cen = [a[i:i + n] for i in range(0, len(a), n)]
        cov = 0
        for c in cen:
            # |D x - a|^2 = sum a_i^2 + sum_{x_i = 1} (D^2 - 2 D a_i), built up over the coordinates
            val = [sum(v * v for v in c)]
            for i in range(n):
                g = D * D - 2 * D * c[i]
                val += [v + g for v in val]
            lim = k * D * D
            for x, v in enumerate(val):
                if (4 * v < lim) if is_open else (4 * v <= lim):
                    cov |= 1 << x
        return cov

    def closure(S, A):
        """Rules R1-R4. Returns (A, B) or None if the node is closed."""
        B = 0
        for s in S:
            B |= 1 << s
        changed = True
        while changed:
            changed = False
            if B & ~A:
                return None
            bad = 0
            for b in bits_of(B):
                bad |= far_k[b]
            if A & bad:
                A &= ~bad
                changed = True
                continue
            for v in bits_of(A):
                if not far_m[v] & A:
                    A &= ~(1 << v)
                    changed = True
            for x in range(size):
                if B >> x & 1 or far_k[x] & A:
                    continue
                if not A >> x & 1:
                    return None  # x fits to every set of the node, but no set of the node contains x
                B |= 1 << x
                changed = True
        return A, B

    stats = dict(nodes=0, covers=0, rules=0, c=0, e=0, m=0, depth=0)
    used = 0
    todo = [("", [0, t], lens)]
    while todo:
        p, S, A = todo.pop()
        stats["nodes"] += 1
        stats["depth"] = max(stats["depth"], len(S) - 2)
        res = closure(S, A)
        if res is None:
            stats["rules"] += 1
            continue
        A, B = res
        if (p or "/") not in rec:
            raise Bad(f"open node {p!r}: no record")
        kind, data, reps = rec[p or "/"]
        used += 1
        if kind == "c":
            H = A & ~covered(data)
            if not H:
                stats["covers"] += 1
                if reps:
                    raise Bad("children of a covered node")
                continue
            stats["c"] += 1
        elif kind == "e":
            v = int(data)
            if not B >> v & 1:
                raise Bad(f"{p}: 'e' vertex not in B")
            H = A & far_m[v]
            stats["e"] += 1
        elif kind == "m":
            x = int(data)
            if A >> x & 1 or far_k[x] & B:
                raise Bad(f"{p}: 'm' vertex")
            H = A & far_k[x]
            stats["m"] += 1
        else:
            raise Bad(f"{p}: record of kind {kind}")
        if H & B:
            raise Bad(f"{p}: the hitting set meets B")
        gens = [(i, j) for i in range(n) for j in range(i + 1, n) if all((s >> i ^ s >> j) & 1 == 0 for s in S)]
        root_sw = sw if p == "" else 0
        for v in bits_of(A):
            if any(not A >> swap_bits(v, i, j) & 1 for i, j in gens) or (root_sw and not A >> (v ^ root_sw) & 1):
                raise Bad(f"{p}: A is not invariant")
        rest, hit = A, 0
        kids = []
        for q, r in enumerate(reps):
            orb, front = 1 << r, [r]
            while front:
                v = front.pop()
                for w in [swap_bits(v, i, j) for i, j in gens] + ([v ^ root_sw] if root_sw else []):
                    if not orb >> w & 1:
                        orb |= 1 << w
                        front.append(w)
            kids.append((p + DIGITS[q // 62] + DIGITS[q % 62], S + [r], rest))
            rest &= ~orb
            hit |= orb
        if H & ~hit:
            raise Bad(f"{p}: branching is not exhaustive")
        todo += kids
    stats["records"] = len(rec)
    if used != len(rec):
        stats["unused"] = len(rec) - used
    return (n, k, m, C, head["mode"]), stats


def main():
    d = sys.argv[1]
    done, total, t0 = {}, 0, time.time()
    for f in sorted(glob.glob(os.path.join(d, "*.cert"))):
        try:
            key, st = verify_file(f)
        except Bad as e:
            print(f"INVALID {os.path.basename(f)}: {e}")
            continue
        done[key] = st
        total += st["nodes"]
        print(f"VALID {os.path.basename(f)} C={key[3]} {key[4]} " + " ".join(f"{a}={b}" for a, b in st.items()), flush=True)
    if len(sys.argv) > 4:
        n, C, mode = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        need = [(n, k, m, C, mode) for k in range(1, n + 1) for m in range((k + 1) // 2, k + 1)]
        miss = [q[1:3] for q in need if q not in done]
        if miss:
            print(f"NOT PROVED: n={n} C={C} {mode}: missing or invalid lenses (k, m): {miss}")
            sys.exit(1)
        print(f"PROVED: every subset of {{0,1}}^{n} is covered by {C} {mode} balls of its own diameter "
              f"({len(need)} lenses, {total} nodes, {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
