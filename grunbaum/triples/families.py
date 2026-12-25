"""All maximal families of w-subsets of {1..n} (n >= 2w) that lie in one ball of radius^2 w/2, up to permutations of {1..n}.

Every such family lies in a shifted one that fits (sort the coordinates of the centre), see check_layer.py. All shifted families that fit are visited: a family is
given by its generators (an antichain of the shift order), which are added in increasing number; the ideals of any two generators must fit together.

usage: python3 families.py n w open|closed FILE [seconds]      FILE: one family per line, sets as numbers of bits (hexadecimal masks)
"""
import itertools
import sys
import time
from collections.abc import Sequence
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.joinpath("cubes")))
from geom import meb  # noqa: E402

n, w, kind, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
limit = float(sys.argv[5]) if len(sys.argv) > 5 else 60
sets = sorted(itertools.combinations(range(n), w), key=lambda s: (sum(s), s))
index = {s: i for i, s in enumerate(sets)}
X = np.zeros((len(sets), n))
for i, s in enumerate(sets):
    X[i, list(s)] = 1
near = 0


def least_norm(P: np.ndarray) -> float:
    """min |p|^2 over the convex hull of the rows of P (Wolfe)"""
    act, lam = [int(np.argmin((P * P).sum(1)))], np.array([1.0])
    p = P[act[0]].copy()
    for _ in range(2000):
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
    return float(p @ p)


def fits(mask: int) -> bool:
    global near
    F = [i for i in range(len(sets)) if mask >> i & 1]
    v = least_norm(X[F])
    if abs(v - w / 2) < 1e-7:
        near += 1
        r2 = meb([tuple(int(a) for a in X[i]) for i in F])[1]
        return 2 * r2 <= w if kind == "closed" else 2 * r2 < w
    return v > w / 2


def ideal(s: Sequence[int]) -> int:
    """all sets that are <= s position by position"""
    return sum(1 << i for i, t in enumerate(sets) if all(a <= b for a, b in zip(t, s)))


t0 = time.time()
down = [ideal(s) for s in sets]
allowed = [i for i in range(len(sets)) if fits(down[i])]
ok = {(a, b) for a, b in itertools.combinations(allowed, 2) if down[a] >> b & 1 or down[b] >> a & 1 or fits(down[a] | down[b])}
good = {a: sum(1 << b for b in allowed if (min(a, b), max(a, b)) in ok or a == b) for a in allowed}
found: list[int] = []
calls, complete = 0, True


def go(F: int, cand: int) -> None:
    """cand: allowed sets outside F that fit pairwise with the generators of F and that are not excluded"""
    global calls, complete
    can = []
    for b in allowed:
        if cand >> b & 1 and not F >> b & 1:
            calls += 1
            if F == 0 or fits(F | down[b]):
                can.append(b)
    if time.time() - t0 > limit:
        complete = False
        return
    if not can:
        if not any(not F >> b & 1 and fits(F | down[b]) for b in allowed):
            found.append(F)
        return
    rest = sum(1 << b for b in can)
    # branch on the last (largest) candidate x: either x is in the family, or no set above x is
    x = can[-1]
    go(F | down[x], rest & good[x])
    go(F, rest & ~sum(1 << b for b in can if down[b] >> x & 1))


go(0, sum(1 << a for a in allowed))
found = sorted(set(found), key=lambda f: -bin(f).count("1"))
name = "123456789abcdefgh"
with open(path, "w") as f:
    for F in found:
        members = [i for i in range(len(sets)) if F >> i & 1]
        f.write(" ".join(f"{sum(1 << e for e in sets[i]):x}" for i in members) + "\n")
print(f"n={n} w={w} {kind}: {len(sets)} sets, {len(allowed)} allowed, {len(found)} maximal families{'' if complete else ' (NOT COMPLETE)'}, {calls} tests, {near} exact, {time.time() - t0:.1f} s")
for F in found[:12]:
    print("  ", bin(F).count("1"), " ".join("".join(name[e] for e in sets[i]) for i in range(len(sets)) if F >> i & 1 and not any(F >> j & 1 and j != i and down[j] >> i & 1 for j in range(len(sets)))))
