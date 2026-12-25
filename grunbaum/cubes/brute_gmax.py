"""Ground truth for small cubes: g_max(n, k) = max of g(V) over all V in {0,1}^n of Hamming diameter k, both kinds of balls.

No reduction is used: all inclusion-maximal sets of diameter at most k are enumerated (Bron-Kerbosch), one representative
per orbit of the full group of the cube is kept, and the exact covering number is computed by the old oracle
(cover.py of the parent folder: SAT over partitions with exact rational minimum enclosing balls).
usage: python3 brute_gmax.py n k
"""
import itertools
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cover import check_cover, cover  # noqa: E402

n, k = int(sys.argv[1]), int(sys.argv[2])
N = 1 << n
near = [sum(1 << y for y in range(N) if y != x and bin(x ^ y).count("1") <= k) for x in range(N)]
images = []
for p in itertools.permutations(range(n)):
    base = [sum((x >> i & 1) << p[i] for i in range(n)) for x in range(N)]
    images += [[b ^ s for b in base] for s in range(N)]
images = np.array(images, dtype=np.uint64)
pw = np.array([1 << i for i in range(N)], dtype=np.uint64)
seen, reps, total = set(), [], 0


def visit(R):
    global total
    total += 1
    if R in seen:
        return
    idx = [i for i in range(N) if R >> i & 1]
    im = np.bitwise_or.reduce(pw[images[:, idx]], axis=1)
    seen.update(int(v) for v in np.unique(im))
    reps.append(idx)


def bk(R, P, X):
    if not P and not X:
        visit(R)
        return
    best, u = -1, None
    for v in range(N):
        if (P | X) >> v & 1:
            c = bin(P & near[v]).count("1")
            if c > best:
                best, u = c, v
    for v in range(N):
        if P >> v & 1 and not near[u] >> v & 1:
            bk(R | 1 << v, P & near[v], X & near[v])
            P &= ~(1 << v)
            X |= 1 << v


sys.setrecursionlimit(10000)
bk(1, near[0], 0)  # every orbit has a member containing 0
out = []
for mode in ("open", "closed"):
    best = 0
    for idx in reps:
        pts = [tuple(x >> i & 1 for i in range(n)) for x in idx]
        C = max(best, 1)
        while True:
            res = cover(pts, C, Fraction(k, 4), mode == "open")
            if res:
                assert check_cover(pts, *res, Fraction(k, 4), mode == "open")
                break
            C += 1
        best = max(best, C)
    out.append(f"{mode}={best}")
print(f"n={n} k={k} maximal sets with 0: {total}, orbits: {len(reps)}, sizes {min(map(len, reps))}..{max(map(len, reps))}, g_max: {' '.join(out)}")
