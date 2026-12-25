"""Test of check_tern: random small problems in {-1,0,1}^3 and {-1,0,1}^4 are compared with a search through all sets V.

A problem that check_tern proves although a counterexample V exists would mean an unsound checker. The opposite (no counterexample, not proved) is
possible: check_tern uses the earlier configurations only through pairs of free points.

usage: python3 test_check_tern.py [rounds] [seed]
"""
import itertools
import os
import random
import subprocess
import sys
import tempfile
from collections.abc import Sequence

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
PROGRAM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", "check_tern")


def dist(x: Sequence[int], y: Sequence[int]) -> int:
    return sum((a - b) ** 2 for a, b in zip(x, y))


def hexadecimal(points: Sequence[int], size: int) -> str:
    return "".join("0123456789abcdef"[sum(1 << j for j in range(4) if i + j in points)] for i in range(0, size, 4))


def one_round(rng: random.Random, problems: int) -> Sequence[int]:
    n, D = rng.choice([3, 3, 4]), rng.choice([4, 12, 60])
    k, C, mode = rng.randint(3, 3 * n), rng.randint(1, 3), rng.choice(["open", "closed"])
    pts = [tuple(x // 3 ** i % 3 - 1 for i in range(n)) for x in range(3 ** n)]
    num = {p: i for i, p in enumerate(pts)}
    z = rng.randint(0, n)
    s = num[(0,) * z + (-1,) * (n - z)]
    group = [g for perm in itertools.permutations(range(n)) for sg in itertools.product((1, -1), repeat=n)
             if (g := lambda x, perm=perm, sg=sg: tuple(sg[i] * x[perm[i]] for i in range(n)))(pts[s]) == pts[s]]
    covers = [[tuple(min(2 * D, max(0, D * (rng.choice(pts)[i] + 1) + rng.randint(-D // 2, D // 2))) for i in range(n)) for _ in range(C)] for _ in range(25)]
    wide = 2 * D > 61
    enc = lambda c: "".join((DIGITS[v // 62] if wide else "") + DIGITS[v % 62] for a in c for v in a)
    text, leaves, truth = [], [], []
    for q in range(problems):
        S: list[int] = []
        for v in rng.sample(range(len(pts)), len(pts)):
            if len(S) < rng.randint(1, 4) and all(dist(pts[v], pts[w]) <= k for w in S):
                S.append(v)
        B = set(S) | {v for v in rng.sample(range(len(pts)), 2) if rng.random() < 0.3}
        early = {l: [r for r in rng.sample(range(len(pts)), rng.randint(0, 3)) if r not in S] for l in range(2, len(S) + 1)}
        images = [[num[g(pts[x])] for x in (*S[:l - 1], r)] for l, reps in early.items() for r in reps for g in group]
        if tidy := rng.random() < 0.8:  # as the verifier of the tree leaves it: B is possible, and so is every point of A with B
            B = {v for v in B if v in S or all(dist(pts[v], pts[w]) <= k for w in B)}
        lone = {v for x in images for v in x if set(x) <= {*S, v}}
        pool = [v for v in range(len(pts)) if not tidy or (v not in lone and all(dist(pts[v], pts[w]) <= k for w in B))]
        A = B | set(rng.sample(pool, min(len(pool), rng.randint(3, 13))))
        refs = []
        for _ in range(rng.choice([5, 20, 60, 200])):
            sign, perm = [rng.randint(0, 1) for _ in range(n)], rng.sample(range(n), n)
            refs.append((rng.randrange(len(covers)), perm, sign))
        text.append(f"{q:03d} s " + ",".join(f"{i:x}:" + "".join(DIGITS[2 * p + e] for p, e in zip(perm, sign)) for i, perm, sign in refs) + " -")
        confs = ";".join(f"{l}:{','.join(map(str, r))}" for l, r in early.items() if r) or "-"
        leaves.append(f"{q:03d} {','.join(map(str, S))} {hexadecimal(A, len(pts))} {hexadecimal(B, len(pts))} {confs}")
        # all V with B <= V <= A
        free = sorted(A - B)
        bit = {v: 1 << i for i, v in enumerate(free)}
        never = []  # sets of free points that are not all in V
        void = any(dist(pts[v], pts[w]) > k for v in B for w in B)
        for v, w in itertools.combinations(sorted(A), 2):
            if dist(pts[v], pts[w]) > k:
                never.append(sum(bit.get(u, 0) for u in (v, w)))
        for image in images:
            if all(x in A for x in image):
                never.append(sum(bit.get(u, 0) for u in set(image)))
        some = []  # sets of free points of which V has at least one
        for i, perm, sign in refs:
            balls = [tuple((-1 if e else 1) * (a[p] - D) for p, e in zip(perm, sign)) for a in covers[i]]
            inside = lambda v: any((4 * t < k * D * D if mode == "open" else 4 * t <= k * D * D) for b in balls for t in [sum((D * x - y) ** 2 for x, y in zip(pts[v], b))])
            left = {v for v in A if not inside(v)}
            if not left & B:
                some.append(sum(bit[v] for v in left))
        exists = not void and any(all(V & x != x for x in never) and all(V & x for x in some) for V in range(1 << len(free)))
        truth.append(exists)
    with tempfile.TemporaryDirectory() as d:
        cert, cov = os.path.join(d, "a.cert"), os.path.join(d, "a.cov")
        with open(cert, "w") as f:
            f.write("# test\n" + "\n".join(text) + "\n")
        with open(cov, "w") as f:
            f.write("\n".join(map(enc, covers)) + "\n")
        out = subprocess.run([PROGRAM, *map(str, (n, k, C)), mode, str(D), str(s), cert, cov], input="\n".join(leaves) + "\n", capture_output=True, text=True).stdout.splitlines()
    failed = {l.split()[1].rstrip(":"): l for l in out if l.startswith("FAILED")}
    strange = [l for l in failed.values() if "do not contradict" not in l]
    if strange or not out:
        sys.exit(f"unexpected answer: {strange[:1]}")
    proved = [f"{q:03d}" not in failed for q in range(problems)]
    if all(proved) != (out[-1] == f"ALL OK {problems}"):
        sys.exit("the last line does not agree with the others")
    return (sum(p and t for p, t in zip(proved, truth)), sum(p and not t for p, t in zip(proved, truth)), sum(not p and t for p, t in zip(proved, truth)),
            sum(not p and not t for p, t in zip(proved, truth)))


def main() -> None:
    rounds, seed = (*map(int, sys.argv[1:3]), 40, 1)[:2] if len(sys.argv) > 2 else (int(sys.argv[1]) if len(sys.argv) > 1 else 40, 1)
    rng = random.Random(seed)
    unsound, right, open_, weak = map(sum, zip(*(one_round(rng, 40) for _ in range(rounds))))
    print(f"proved, no counterexample: {right}; not proved, there is one: {open_}; not proved, there is none: {weak}; PROVED WRONGLY: {unsound}")
    sys.exit(unsound > 0)


if __name__ == "__main__":
    main()
