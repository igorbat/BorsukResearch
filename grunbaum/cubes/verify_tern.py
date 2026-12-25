"""Independent verifier of the cover-tree certificates for the Gruenbaum problem on {-1,0,1}^n (stored as {0,1,2}^n).

It shares no code with the search engine: everything is rebuilt from the definitions with Python integers.

What a verified directory proves. Fix n, C and the kind of balls. Let V be a subset of {-1,0,1}^n of squared diameter
k >= 1. V lies in an inclusion-maximal set V* of squared diameter k. Let m be the least squared eccentricity of a point of
V* in V*, and let s be a point with this eccentricity whose number z of zero coordinates is the least (order=min) or the
largest (order=max) among such points. By the triangle inequality k <= 4m, and m <= k. A signed permutation of the
coordinates maps s to (0^z, (-1)^(n-z)). So V* contains s, lies in {v : d2(v, s) <= m}, and every v in V* has a partner in
V* at d2 >= m, even at d2 >= m + 1 if v comes strictly before s in the order. If the tree of every (k, m, z) is verified,
with one common order, then V* (hence V) is covered by C balls of diameter sqrt(k).

Node = (S, A): all such V* with S <= V* <= A. Checked for every node, as in verify_tree.py:
  rules R1-R4 are recomputed; a node closed by them needs no record;
  'c' at most C centres, W = uncovered points of A, W must miss B; W empty: the node is closed;
  'e' v in B, H = its possible partners in A, H must miss B;    'm' x outside A compatible with B, H = points of A at d2 > k from x;
  A is invariant under the signed permutations fixing every point of S; the orbits of the representatives contain W (or H);
  child i adds representative i to S and removes the orbits of the representatives 1..i-1 from A.

usage: python3 -I verify_tern.py DIR n C open|closed [kmin kmax]     (kmin, kmax: check only these k)
"""
import functools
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


class Cube:
    def __init__(self, n):
        self.n, self.size = n, 3 ** n
        self.pt = [tuple(x // 3 ** i % 3 for i in range(n)) for x in range(self.size)]
        self.code = {p: x for x, p in enumerate(self.pt)}
        sq = (0, 1, 4)
        self.dist = [[sum(sq[abs(a - b)] for a, b in zip(p, q)) for q in self.pt] for p in self.pt]
        self.zeros = [p.count(1) for p in self.pt]

    @functools.lru_cache(maxsize=None)
    def at_least(self, d):
        """at_least(d)[x] = bit set of the points at squared distance >= d from x."""
        return [sum(1 << y for y, e in enumerate(row) if e >= d) for row in self.dist]

    @functools.lru_cache(maxsize=None)
    def flip(self, i):
        return [self.code[p[:i] + (2 - p[i],) + p[i + 1:]] for p in self.pt]

    @functools.lru_cache(maxsize=None)
    def swap(self, i, j, sign):
        out = []
        for p in self.pt:
            q = list(p)
            q[i], q[j] = (p[j], p[i]) if sign > 0 else (2 - p[j], 2 - p[i])
            out.append(self.code[tuple(q)])
        return out

    def generators(self, S):
        """Generators of the group of signed permutations that fix every point of S."""
        n, col = self.n, [tuple(self.pt[s][i] - 1 for s in S) for i in range(self.n)]
        gens = [self.flip(i) for i in range(n) if not any(col[i])]
        for i in range(n):
            for j in range(i + 1, n):
                if col[i] == col[j]:
                    gens.append(self.swap(i, j, 1))
                elif col[i] == tuple(-c for c in col[j]):
                    gens.append(self.swap(i, j, -1))
        for g in gens:
            assert all(g[s] == s for s in S)
        return gens


def closure(U, far_k, partner, S, A):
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
            if not partner[v] & A:
                A &= ~(1 << v)
                changed = True
        for x in range(U.size):
            if B >> x & 1 or far_k[x] & A:
                continue
            if not A >> x & 1:
                return None  # x fits to every set of the node, but no set of the node contains x
            B |= 1 << x
            changed = True
    return A, B


def root(U, k, m, z, order):
    n = U.n
    s = U.code[(1,) * z + (0,) * (n - z)]
    lens = sum(1 << x for x in range(U.size) if U.dist[s][x] <= m)
    first = [(U.zeros[x] < z) if order == "min" else (U.zeros[x] > z) for x in range(U.size)]
    partner = [(U.at_least(m + 1) if first[x] else U.at_least(m))[x] for x in range(U.size)]
    return s, lens, partner


def verify_file(U, path, want):
    head, rec = None, {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if head is None:
                    head = dict(t.split("=") for t in line[1:].split())
                continue
            f4 = line.split()
            if len(f4) != 4:
                raise Bad("damaged line")
            p, kind, data, reps = f4
            if p in rec:
                raise Bad(f"duplicate record {p}")
            rec[p] = (kind, data, [] if reps == "-" else [int(r) for r in reps.split(",")])
    if head is None:
        raise Bad("no header")
    n, C, mode, k, m, z, order = want
    s, lens, partner = root(U, k, m, z, order)
    expect = dict(n=str(n), amax="2", k=str(k), m=str(m), C=str(C), mode=mode, sw="0", S0=str(s), order=order)
    if any(head.get(q) != v for q, v in expect.items()):
        raise Bad(f"header {head} instead of {expect}")
    D = int(head["D"])
    if D < 1:
        raise Bad("D")
    width = 2 if 2 * D > 61 else 1
    far_k = U.at_least(k + 1)
    is_open = mode == "open"

    def covered(data):
        if len(data) % (n * width) or len(data) > C * n * width:
            raise Bad("centres")
        a = [VAL[c] for c in data]
        if width == 2:
            a = [a[i] * 62 + a[i + 1] for i in range(0, len(a), 2)]
        cov = 0
        for q in range(0, len(a), n):
            c = a[q:q + n]
            val = [0]
            for i in reversed(range(n)):  # code = sum of p_i 3^i: coordinate 0 varies fastest
                add = [(D * t - c[i]) ** 2 for t in (0, 1, 2)]
                val = [v + w for v in val for w in add]
            for x, v in enumerate(val):
                if (4 * v < k * D * D) if is_open else (4 * v <= k * D * D):
                    cov |= 1 << x
        return cov

    nodes = used = depth = 0
    todo = [("", [s], lens)]
    while todo:
        p, S, A = todo.pop()
        nodes += 1
        depth = max(depth, len(S) - 1)
        res = closure(U, far_k, partner, S, A)
        if res is None:
            continue
        A, B = res
        if (p or "/") not in rec:
            raise Bad(f"open node {p!r}: no record")
        kind, data, reps = rec[p or "/"]
        used += 1
        if kind == "c":
            H = A & ~covered(data)
            if not H:
                if reps:
                    raise Bad("children of a covered node")
                continue
        elif kind == "e":
            v = int(data)
            if not B >> v & 1:
                raise Bad(f"{p}: 'e' vertex not in B")
            H = A & partner[v]
        elif kind == "m":
            x = int(data)
            if A >> x & 1 or far_k[x] & B:
                raise Bad(f"{p}: 'm' vertex")
            H = A & far_k[x]
        else:
            raise Bad(f"{p}: record of kind {kind}")
        if H & B:
            raise Bad(f"{p}: the hitting set meets B")
        gens = U.generators(S)
        for g in gens:
            if any(not A >> g[v] & 1 for v in bits_of(A)):
                raise Bad(f"{p}: A is not invariant")
        rest, hit, kids = A, 0, []
        for q, r in enumerate(reps):
            orb, front = 1 << r, [r]
            while front:
                v = front.pop()
                for g in gens:
                    if not orb >> g[v] & 1:
                        orb |= 1 << g[v]
                        front.append(g[v])
            kids.append((p + DIGITS[q // 62] + DIGITS[q % 62], S + [r], rest))
            rest &= ~orb
            hit |= orb
        if H & ~hit:
            raise Bad(f"{p}: branching is not exhaustive")
        todo += kids
    if used != len(rec):
        raise Bad(f"{len(rec) - used} records are not reached")
    return nodes, depth


def main():
    d, n, C, mode = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    kmin, kmax = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (1, 4 * n)
    if mode not in ("open", "closed"):
        sys.exit("mode")
    t0, U = time.time(), Cube(n)
    orders = set()
    for f in glob.glob(os.path.join(d, f"t{n}_*.cert")):
        with open(f) as g:
            orders.add(dict(t.split("=") for t in g.readline()[1:].split()).get("order"))
    if len(orders) != 1 or not orders <= {"min", "max"}:
        sys.exit(f"NOT PROVED: orders {orders}")
    order = orders.pop()
    dists = sorted(set(U.dist[0]) | {e for row in U.dist for e in row})
    bad, roots, void, total, deep = [], 0, 0, 0, 0
    for k in dists:
        if not max(1, kmin) <= k <= kmax:
            continue
        for m in range((k + 3) // 4, k + 1):
            for z in range(n + 1):
                roots += 1
                f = os.path.join(d, f"t{n}_k{k}_m{m}_z{z}.cert")
                if not os.path.exists(f):
                    s, lens, partner = root(U, k, m, z, order)
                    if closure(U, U.at_least(k + 1), partner, [s], lens) is None:
                        void += 1
                    else:
                        bad.append((k, m, z, "missing"))
                    continue
                try:
                    nodes, depth = verify_file(U, f, (n, C, mode, k, m, z, order))
                    total, deep = total + nodes, max(deep, depth)
                except Bad as e:
                    bad.append((k, m, z, str(e)[:200]))
    for b in bad[:20]:
        print("BAD", b)
    part = "" if (kmin, kmax) == (1, 4 * n) else f" of squared diameter {kmin}..{kmax}"
    if bad:
        print(f"NOT PROVED: n={n} C={C} {mode}{part}: {len(bad)} of {roots} roots are missing or invalid")
        sys.exit(1)
    print(f"PROVED: every subset of {{-1,0,1}}^{n}{part} is covered by {C} {mode} balls of its own diameter "
          f"({roots} roots, {void} of them void without a file, {total} nodes, depth {deep}, {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
