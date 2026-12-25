"""Ground truth for the claims of the parity proof (verify_parity.py) in small cubes, by brute force.

B(n, k): the least C such that every set X of even points with distances <= k - 1 is covered by C balls up to at most one of its points;
A(n, k): the least C such that X + 0 is covered by C balls for every set X of points of the parity of k with distances <= k - 1 among
         themselves and <= k to 0 that has a point at distance k from 0.
Balls: diameter sqrt(k). Both numbers grow with X, so only maximal sets are needed; they are enumerated by Bron-Kerbosch and reduced by the
symmetries of the cube. The covering numbers are computed by the old exact oracle (cover.py).
usage: python3 brute_half.py n k [open|closed]
"""
import itertools
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cover import check_cover, cover  # noqa: E402

n, k = int(sys.argv[1]), int(sys.argv[2])
mode = sys.argv[3] if len(sys.argv) > 3 else "open"
N = 1 << n
w = [bin(x).count("1") for x in range(N)]
perms = list(itertools.permutations(range(n)))
moved = np.array([[sum((x >> i & 1) << p[i] for i in range(n)) for x in range(N)] for p in perms], dtype=np.int64)
sys.setrecursionlimit(100000)


def maximal(points, first):
    """The maximal sets of pairwise distance <= k - 1 among the points that contain the point `first` (None: any)."""
    near = {x: frozenset(y for y in points if y != x and w[x ^ y] <= k - 1) for x in points}
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & near[v]))
        for v in list(P - near[u]):
            bk(R + [v], P & near[v], X & near[v])
            P = P - {v}
            X = X | {v}

    if first is None:
        bk([], frozenset(points), frozenset())
    else:
        bk([first], near[first], frozenset())
    return out


def orbits(sets, shifts):
    """One set per orbit under the coordinate permutations, followed by the translations by the points of the set if `shifts`."""
    seen, reps = set(), []
    for X in sets:
        if X in seen:
            continue
        reps.append(X)
        im = moved[:, X]
        for s in range(len(X)) if shifts else [None]:
            Y = np.sort(im if s is None else im ^ im[:, s: s + 1], axis=1)
            seen.update(map(tuple, np.unique(Y, axis=0).tolist()))
    return reps


def least(pts, C):
    """Do C balls cover the points?"""
    pts = [tuple(x >> i & 1 for i in range(n)) for x in pts]
    if not pts:
        return True
    res = cover(pts, C, Fraction(k, 4), mode == "open")
    if res:
        assert check_cover(pts, *res, Fraction(k, 4), mode == "open")
    return bool(res)


half = orbits(maximal([x for x in range(N) if w[x] % 2 == 0], 0), True)
b = 1
for X in half:
    while not any(least([y for y in X if y != x], b) for x in X):
        b += 1
full = 1
for X in half:
    while not least(X, full):
        full += 1
side = orbits([X for X in maximal([x for x in range(N) if w[x] % 2 == k % 2 and w[x] <= k], None) if any(w[x] == k for x in X)], False)
a = 1
for X in side:
    while not least((0, *X), a):
        a += 1
print(f"n={n} k={k} {mode}: {len(half)} maximal halves, whole {full} balls, B={b}; {len(side)} sets with a point of the other half, A={a}")
