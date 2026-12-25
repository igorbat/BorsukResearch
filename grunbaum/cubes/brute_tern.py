"""Ground truth for small ternary cubes, both kinds of balls: the largest exact covering number over the inclusion-maximal
sets V of squared diameter at most k in {-1,0,1}^n that satisfy 4 ecc2(v) >= k for all v in V (these are exactly the sets
the roots (k, m, z) stand for; every V of squared diameter k qualifies). No reduction and no tree: Bron-Kerbosch, one
representative per orbit of the full symmetry group, exact oracle cover.py (SAT over partitions, rational balls).
usage: python3 brute_tern.py n k [nmax_orbits]
"""
import itertools
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cover import check_cover, cover  # noqa: E402

n, k = int(sys.argv[1]), int(sys.argv[2])
pts = list(itertools.product((-1, 0, 1), repeat=n))
idx = {p: i for i, p in enumerate(pts)}
N = len(pts)
dist = [[sum((a - b) ** 2 for a, b in zip(p, q)) for q in pts] for p in pts]
near = [sum(1 << j for j in range(N) if j != i and dist[i][j] <= k) for i in range(N)]
group = [[idx[tuple(e * p[q] for e, q in zip(eps, perm))] for p in pts]
         for perm in itertools.permutations(range(n)) for eps in itertools.product((-1, 1), repeat=n)]


def bits(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


found = []


def bk(R, P, X):
    if not P and not X:
        found.append(R)
        return
    piv = max(bits(P | X), key=lambda u: (near[u] & P).bit_count())
    for v in list(bits(P & ~near[piv])):
        bk(R | 1 << v, P & near[v], X & near[v])
        P &= ~(1 << v)
        X |= 1 << v


bk(0, (1 << N) - 1, 0)
reps = {}
for V in found:
    vs = list(bits(V))
    diam = max(dist[a][b] for a in vs for b in vs)
    ecc = min(max(dist[a][b] for b in vs) for a in vs)
    if 4 * ecc < k:
        continue
    reps.setdefault(min(tuple(sorted(g[v] for v in vs)) for g in group), diam)
g = {}
for mode in ("open", "closed"):
    left, C, top = list(reps), 0, {}
    while left:
        C += 1
        nxt = []
        for V in left:
            P = [pts[v] for v in V]
            r = cover(P, C, Fraction(k, 4), mode == "open")
            if r is None:
                nxt.append(V)
            else:
                assert check_cover(P, r[0], r[1], Fraction(k, 4), mode == "open")
                if reps[V] == k:
                    top[k] = C
        left = nxt
    g[mode] = (C, top.get(k))
print(f"n={n} k={k} maximal sets: {len(found)}, orbits: {len(reps)}, g_max: open={g['open'][0]} closed={g['closed'][0]}"
      f" (diameter exactly k: open={g['open'][1]} closed={g['closed'][1]})")
