"""Second, deliberately naive verifier for {-1,0,1}^n: boolean numpy arrays, the whole group of signed permutations listed
explicitly (no generators), rules applied in another order. Used only to cross-check verify_tern.py.

usage: python3 naive_tern.py DIR n C open|closed order            every root of the directory, compared with verify_tern.py
       python3 naive_tern.py DIR n C open|closed order mutate     random damage: both verifiers must give the same verdict"""
import itertools
import os
import random
import re
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_tern as vt  # noqa: E402

d, n, C, mode, order = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
N = 3 ** n
P = np.array([[x // 3 ** i % 3 for i in range(n)] for x in range(N)])
D2 = ((P[:, None, :] - P[None, :, :]) ** 2).sum(-1)
pw = 3 ** np.arange(n)
Z = (P == 1).sum(1)
G = np.array([(np.where(np.array(e) > 0, P[:, list(q)], 2 - P[:, list(q)]) * pw).sum(1)
              for q in itertools.permutations(range(n)) for e in itertools.product((1, -1), repeat=n)], dtype=np.int32)


def close(S, A, k, need):
    A, B = A.copy(), np.zeros(N, bool)
    B[S] = True
    while True:
        a0, b0 = A.copy(), B.copy()
        if (B & ~A).any():
            return None
        far = np.where(A, D2, -1).max(1)            # largest squared distance to a point of A
        fits = far <= k
        if (fits & ~A).any():
            return None
        B |= fits
        A &= far >= need
        A &= (D2[B] <= k).all(0)
        if (A == a0).all() and (B == b0).all():
            return A, B


def valid(lines, k, m, z):
    try:
        head = dict(t.split("=") for t in lines[0][1:].split())
        rec = {}
        for l in lines[1:]:
            p, t, data, reps = l.split()
            if p in rec:
                return False
            rec[p] = (t, data, [] if reps == "-" else list(map(int, reps.split(","))))
        s = int((np.array([1] * z + [0] * (n - z)) * pw).sum())
        if (head["n"], head["amax"], head["k"], head["m"], head["C"], head["mode"], head["sw"], head["S0"], head["order"]) != (
                str(n), "2", str(k), str(m), str(C), mode, "0", str(s), order):
            return False
        need = m + ((Z < z) if order == "min" else (Z > z)).astype(int)
        Dg, seen, stack = int(head["D"]), 0, [("/", [s], D2[s] <= m, G[G[:, s] == s])]
        while stack:
            p, S, A, H = stack.pop()
            if (c := close(S, A, k, need)) is None:
                continue
            A, B = c
            t, data, reps = rec[p]
            seen += 1
            if t == "c":
                a = np.array([vt.VAL[c] for c in data]).reshape(-1, n)
                if len(a) > C:
                    return False
                q = 4 * ((Dg * P[:, None, :] - a[None]) ** 2).sum(-1)
                W = A & ~((q < k * Dg * Dg) if mode == "open" else (q <= k * Dg * Dg)).any(1)
                if not W.any():
                    if reps:
                        return False
                    continue
            elif t == "e":
                if not B[int(data)]:
                    return False
                W = A & (D2[int(data)] >= need[int(data)])
            elif t == "m":
                if A[int(data)] or (D2[int(data)][B] > k).any():
                    return False
                W = A & (D2[int(data)] > k)
            else:
                return False
            if (W & B).any() or not A[H[:, A]].all():
                return False
            left = A.copy()
            for i, r in enumerate(reps):
                stack.append((("" if p == "/" else p) + vt.DIGITS[i // 62] + vt.DIGITS[i % 62], S + [r], left.copy(), H[H[:, r] == r]))
                orb = np.unique(H[:, r])
                left[orb] = False
                W[orb] = False
            if W.any():
                return False
        return seen == len(rec)
    except (KeyError, ValueError, IndexError):
        return False


U = vt.Cube(n)


def main_verdict(lines, want):
    with tempfile.NamedTemporaryFile("w", suffix=".cert", delete=False) as f:
        f.writelines(lines)
    try:
        vt.verify_file(U, f.name, want)
        return True
    except (vt.Bad, KeyError, ValueError, IndexError):
        return False
    finally:
        os.unlink(f.name)


files = sorted(f for f in os.listdir(d) if f.endswith(".cert"))
rng, same, diff, acc, tried = random.Random(11), 0, [], 0, 0
for name in files:
    k, m, z = map(int, re.match(r"t\d+_k(\d+)_m(\d+)_z(\d+)", name).groups())
    lines = open(os.path.join(d, name)).readlines()
    if len(sys.argv) <= 6:
        jobs = [list(lines)]
    else:
        jobs = []
        for _ in range(12 if len(lines) > 3 else 1):
            if len(lines) < 2:
                break
            L, i = list(lines), rng.randrange(1, len(lines))
            p, t, data, reps = L[i].split()
            r = [] if reps == "-" else reps.split(",")
            what = rng.choice(("record", "rep", "swap", "centre", "ball", "digit", "other"))
            if what == "record":
                del L[i]
            elif what == "rep" and r:
                r.pop(rng.randrange(len(r)))
            elif what == "swap" and len(r) > 1:
                rng.shuffle(r)
            elif what == "other" and r:
                r[rng.randrange(len(r))] = str(rng.randrange(N))
            elif t == "c" and what in ("centre", "ball", "digit"):
                j = rng.randrange(len(data) // n) * n
                if what == "ball":
                    data = data[:j] + data[j + n:]
                elif what == "centre":
                    data = data[:j] + "".join(rng.choice(vt.DIGITS[:61]) for _ in range(n)) + data[j + n:]
                else:
                    j = rng.randrange(len(data))
                    data = data[:j] + rng.choice(vt.DIGITS[:61]) + data[j + 1:]
            else:
                continue
            if what != "record":
                L[i] = f"{p} {t} {data or '-'} {','.join(r) or '-'}\n"
            jobs.append(L)
    for L in jobs:
        a, b = main_verdict(L, (n, C, mode, k, m, z, order)), valid(L, k, m, z)
        tried += 1
        acc += a
        if a == b:
            same += 1
        else:
            diff.append((name, a, b))
print(f"{d}{' (damaged)' if len(sys.argv) > 6 else ''}: {tried} files, both verifiers agree on {same}, accepted by verify_tern {acc}, disagreements {diff[:5]}")
