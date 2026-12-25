"""Second verifier for certificates with isomorph rejection, for small n only. It follows the definitions literally:
the group of the root is a list of all its elements as permutations of the points, the forbidden configurations are the
explicit images of the earlier siblings, all sets are Python sets. Compared with verify_iso.py by test_verify_iso.py.

usage: python3 naive_iso.py DIR n C open|closed [bool]      (prints one line per file: name, ok or the reason)
"""
import glob
import itertools
import os
import re
import sys

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


def check(path, n, C, mode, boolean):
    """Returns 'ok' or the first defect."""
    q = 2 if boolean else 3
    pts = [p[::-1] for p in itertools.product(range(q), repeat=n)]  # code = sum of p_i q^i
    num = {p: i for i, p in enumerate(pts)}
    d2 = [[sum((a - b) ** 2 for a, b in zip(u, v)) for v in pts] for u in pts]
    lines = open(path).read().split("\n")
    head = dict(t.split("=") for t in lines[0][1:].split())
    name = os.path.basename(path)[:-5]
    k, m = (int(v) for v in re.search(r"_k(\d+)_m(\d+)", name).groups())
    if boolean:
        s0 = [0, 2 ** m - 1]
        lens = {x for x in range(len(pts)) if d2[x][0] <= m and d2[x][s0[1]] <= k}
        need = [m] * len(pts)
    else:
        z = int(name.split("_z")[1])
        s0 = [num[(1,) * z + (0,) * (n - z)]]
        lens = {x for x in range(len(pts)) if d2[x][s0[0]] <= m}
        zeros = [p.count(1) for p in pts]
        need = [m + (zeros[x] < z if head.get("order") == "min" else zeros[x] > z) for x in range(len(pts))]
    sw = s0[1] if boolean and m == k else 0
    want = dict(n=n, amax=q - 1, k=k, m=m, C=C, mode=mode, sw=sw, S0=",".join(map(str, s0)))
    if any(head.get(a) != str(b) for a, b in want.items()):
        return "header"
    iso, D, full = int(head.get("iso", 0)), int(head["D"]), int(head.get("full", 0))
    units = head.get("units") == "1"
    if full and not (boolean and iso):
        return "header"
    # the group as permutations of the points. full: all isometries of the cube (m = k) or those that fix 0 (m < k)
    group, stab = [], []  # stab: the elements that fix S0
    for perm in itertools.permutations(range(n)):
        for sg in itertools.product((1, -1), repeat=n) if not boolean or (full and m == k) else [(1,) * n]:
            g = [num[tuple(p[perm[i]] if sg[i] > 0 else q - 1 - p[perm[i]] for i in range(n))] for p in pts]
            if all(g[s] == s for s in s0):
                stab.append(g)
            if full:
                group.append(g)
    group = group or stab
    free = tuple(s0 if m == k else s0[1:]) if full else ()  # points of S0 that are ordinary points of a configuration
    rec = {}
    for line in lines[1:]:
        if line:
            f = line.split()
            if len(f) != 4 or f[0] in rec:
                return "line"
            rec[f[0]] = (f[1], f[2], [] if f[3] == "-" else [int(r) for r in f[3].split(",")])
    width = 2 if (q - 1) * D > 61 else 1

    def images(conf):
        return {frozenset(g[x] for x in conf) for g in group}

    def rules(A, B):
        """The least fixed point of the rules, or None if the node is empty."""
        while True:
            size = (len(A), len(B))
            A = {x for x in A if all(d2[x][b] <= k for b in B)}
            A = {x for x in A if any(d2[x][y] >= need[x] for y in A)}
            if not B <= A:
                return None
            for x in range(len(pts)):
                if x not in B and all(d2[x][y] <= k for y in A):
                    if x not in A:
                        return None
                    B = B | {x}
            if size == (len(A), len(B)):
                return A, B

    def outside(A, data):
        """Points of A outside the balls, or None if the data is damaged."""
        a = [DIGITS.index(c) for c in data]
        if width == 2:
            a = [62 * a[i] + a[i + 1] for i in range(0, len(a), 2)]
        if len(a) % n or len(a) > C * n:
            return None
        balls = [a[i:i + n] for i in range(0, len(a), n)]

        def inside(x):
            for b in balls:
                v = 4 * sum((D * p - c) ** 2 for p, c in zip(pts[x], b))
                if v < k * D * D or (v == k * D * D and mode == "closed"):
                    return True
            return False
        return {x for x in A if not inside(x)}

    todo = [("", (), lens, set(), [])]  # path, chosen points, admissible points, forced points, forbidden configurations
    while todo:
        path_, ch, A, forced, early = todo.pop()
        A = set(A)
        for x in list(A):
            if x in ch or x in s0:
                continue
            for e in range(1 if full else 2, iso + 1):
                s = e + len(free)
                if any(frozenset(T + (x,)) in f for T in itertools.combinations(free + ch, s - 1) for f in early if len(next(iter(f))) == s):
                    A.discard(x)
                    break
        state = rules(A, {*s0, *ch} | forced)
        if state is None:
            continue
        if (path_ or "/") not in rec:
            return f"no record {path_}"
        kind, data, reps = rec[path_ or "/"]
        if "+" in data and not units:
            return "units"
        while state and "+" in data:  # families that leave one point x: x belongs to every set that needs more than C balls
            K, data = data.split("+", 1)
            H = outside(state[0], K)
            if H is None or len(H) > 1:
                return f"unit {path_}"
            state = rules(state[0], state[1] | H) if H else None
        if state is None:
            continue
        A, B = state
        if kind == "c":
            H = outside(A, data)
            if H is None:
                return "centres"
            if not H:
                continue
        elif kind == "e":
            v = int(data)
            if v not in B:
                return "e vertex"
            H = {x for x in A if d2[x][v] >= need[v]}
        elif kind == "m":
            v = int(data)
            if v in A or any(d2[v][b] > k for b in B):
                return "m vertex"
            H = {x for x in A if d2[x][v] > k}
        else:
            return "kind"
        if not reps or len(set(reps)) < len(reps) or any(r in s0 or r in ch or not 0 <= r < len(pts) for r in reps):
            return "reps"
        e = len(ch) + 1
        orbits = []
        for r in reps:
            if (1 if full else 2) <= e <= iso:
                im = images((*free, *ch, r))
                orbits.append({x for x in A if x not in ch and x not in s0 and frozenset((*free, *ch, x)) in im})
            else:
                orb = {g[r] for g in stab if all(g[c] == c for c in ch)}
                if e == 1 and sw:
                    orb |= {num[tuple(p ^ t for p, t in zip(pts[x], pts[sw]))] for x in orb}
                orbits.append(orb)
        if not H <= set().union(*orbits):
            return f"not exhaustive {path_}"
        gone, before = set(), []
        for i, r in enumerate(reps):
            todo.append((path_ + DIGITS[i // 62] + DIGITS[i % 62], (*ch, r), A - gone, B if units else set(), early + list(before)))
            gone |= orbits[i]
            if (1 if full else 2) <= e <= iso:
                before.append(images((*free, *ch, r)))
    return "ok"


if __name__ == "__main__":
    d, n, C, mode = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    for f in sorted(glob.glob(os.path.join(d, "*.cert"))):
        print(os.path.basename(f), check(f, n, C, mode, "bool" in sys.argv))
