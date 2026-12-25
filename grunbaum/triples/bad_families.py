"""Minimal families of w-subsets of {1..n} (n >= 2w) whose shifted closure does not fit into a ball of radius^2 w/2, each with a rational distribution that proves it.

usage: python3 bad_families.py n w open|closed FILE
FILE (json): {"n", "w", "kind", "N", "bad": [{"sets": [...], "weights": [[set, "a/b"], ...]}]}
"""
import itertools
import json
import sys
from collections.abc import Sequence
from fractions import Fraction

import numpy as np

n, w, kind, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
sets = sorted(itertools.combinations(range(1, n + 1), w), key=lambda s: (sum(s), s))
X = np.array([[1.0 if i in s else 0.0 for i in range(1, n + 1)] for s in sets])
limit = Fraction(w, 2)


def solve(A: list[list[Fraction]]) -> list[Fraction] | None:
    """the solution of a square system with the right side in the last column"""
    m = len(A)
    for c in range(m):
        p = next((r for r in range(c, m) if A[r][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                A[r] = [x - A[r][c] * y for x, y in zip(A[r], A[c])]
    return [A[r][m] for r in range(m)]


def least(P: np.ndarray) -> tuple[Sequence[int], np.ndarray]:
    """Wolfe: the active rows and weights of the point of least norm of the convex hull"""
    act, lam = [int(np.argmin((P * P).sum(1)))], np.array([1.0])
    p = P[act[0]].copy()
    for _ in range(3000):
        d = P @ p
        j = int(np.argmin(d))
        if d[j] > p @ p - 1e-11:
            break
        act.append(j)
        lam = np.append(lam, 0.0)
        while True:
            A = P[act]
            G = np.block([[A @ A.T, np.ones((len(act), 1))], [np.ones((1, len(act))), np.zeros((1, 1))]])
            mu = np.linalg.lstsq(G, np.append(np.zeros(len(act)), 1.0), rcond=None)[0][:-1]
            if (mu > 1e-12).all():
                lam = mu
                break
            neg = mu <= 1e-12
            theta = min(1.0, float(np.min(lam[neg] / np.maximum(lam[neg] - mu[neg], 1e-300))))
            lam = theta * mu + (1 - theta) * lam
            keep = lam > 1e-12
            act, lam = [a for a, k in zip(act, keep) if k], lam[keep]
        p = lam @ P[act]
    return act, lam


def witness(F: Sequence[int]) -> Sequence[tuple[int, Fraction]] | None:
    """None if the family fits, otherwise an exact distribution on it with too small a sum of squares"""
    act, lam = least(X[list(F)])
    value = float(((lam @ X[[F[a] for a in act]]) ** 2).sum())
    if value > float(limit) + 1e-7:
        return None
    ids = [F[a] for a in act]
    inner = [[Fraction(len(set(sets[a]) & set(sets[b]))) for b in ids] for a in ids]
    exact = solve([[*row, Fraction(1), Fraction(0)] for row in inner] + [[Fraction(1)] * len(ids) + [Fraction(0), Fraction(1)]])
    lams = exact[:-1] if exact and all(x > 0 for x in exact[:-1]) else [Fraction(x).limit_denominator(10**6) for x in lam]
    lams = [x / sum(lams) for x in lams]
    total = sum(sum((l for l, a in zip(lams, ids) if i in sets[a]), Fraction(0)) ** 2 for i in range(1, n + 1))
    if total < limit or (kind == "open" and total == limit):
        return list(zip(ids, lams))
    if abs(value - float(limit)) < 1e-7 and kind == "closed" and total == limit:
        return None
    if value < float(limit) - 1e-7 or (kind == "open" and value < float(limit) + 1e-7):
        sys.exit(f"no exact witness: {value} {total}")
    return None


def closure(gens: Sequence[int]) -> Sequence[int]:
    return [i for i, t in enumerate(sets) if any(all(a <= b for a, b in zip(t, sets[g])) for g in gens)]


leq = [[all(a <= b for a, b in zip(s, t)) for t in sets] for s in sets]
bad: list[tuple[tuple[int, ...], Sequence[tuple[int, Fraction]]]] = []


def contains(F: set[int], gens: Sequence[int]) -> bool:
    return all(g in F for g in gens)


# minimal bad antichains by size
good_single = []
for i in range(len(sets)):
    down = set(closure([i]))
    if any(contains(down, b) for b, _ in bad):
        continue
    if lam := witness(sorted(down)):
        bad.append(((i,), lam))
    else:
        good_single.append(i)
layer = [(i,) for i in good_single]
size = 1
while layer:
    size += 1
    new = []
    for g in layer:
        for i in good_single:
            if i > g[-1] and not any(leq[i][j] or leq[j][i] for j in g):
                new.append((*g, i))
    layer = []
    for g in new:
        down = set(closure(g))
        if any(contains(down, b) for b, _ in bad):
            continue
        if lam := witness(sorted(down)):
            bad.append((g, lam))
        else:
            layer.append(g)

# the largest shifted family without a bad set
best, sizes = 0, {}


def go(F: frozenset[int], rest: Sequence[int]) -> None:
    global best
    best = max(best, len(F))
    while rest and len(F) + len(rest) > best:
        x, rest = rest[0], rest[1:]
        G = F | set(closure([x]))
        if not any(contains(G, b) for b, _ in bad):
            go(G, [r for r in rest if r not in G])
        rest = [r for r in rest if not leq[x][r]]


go(frozenset(), good_single)
json.dump({"n": n, "w": w, "kind": kind, "N": best, "bad": [{"sets": [sets[i] for i in g], "weights": [[sets[i], str(l)] for i, l in lam]} for g, lam in bad]}, open(path, "w"), indent=0)
print(f"n={n} w={w} {kind}: N = {best}, {len(sets)} sets, {len(bad)} minimal bad families, {len(good_single)} sets allowed; volume bound {-(-len(sets) // best)} for n+1 = {n + 1}")
for g, lam in bad:
    p = [sum((l for i, l in lam if e in sets[i]), Fraction(0)) for e in range(1, n + 1)]
    print("  ", [sets[i] for i in g], "sum p^2 =", sum(x * x for x in p), "p =", " ".join(map(str, p)))
