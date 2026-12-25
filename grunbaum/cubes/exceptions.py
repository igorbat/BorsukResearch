"""The sets that claim A leaves over (lines "% ..." in DIR/*_o*.fam): N = M + o, M has points of one parity, o is a point of the other one, and no cover of
N by CA balls was found. Claim A is saved if N - p is covered by CA balls for every p in M: then only V with V n (parity of M) = M are left (claim W).
Writes DIR/except.fam, lines "name p balls" (name of the type of N, see core_types.py), and DIR/whole.txt, the problems of claim W for the engine
(parity.sh e). Nothing here is trusted: verify_parity.py X checks the covers.

The search is exact: all subsets of N that fit into an open ball of diameter sqrt(k), by exact least enclosing balls in rational numbers, then a cover by them.
usage: python3 exceptions.py DIR n k CA
"""
import glob
import itertools
import os
import random
import sys
from fractions import Fraction

from core_types import canon, image, name_of
from verify_iso import DIGITS

D = 60


def circumball(R):
    """(weights of the centre, radius squared) of the ball with all of R on its boundary and the centre in the affine hull; None if R is dependent."""
    m = len(R)
    A = [[Fraction((a ^ b).bit_count()) for b in R] + [Fraction(1), Fraction(0)] for a in R] + [[Fraction(1)] * m + [Fraction(0), Fraction(1)]]
    for i in range(m + 1):
        if (p := next((r for r in range(i, m + 1) if A[r][i]), None)) is None:
            return None
        A[i], A[p] = A[p], A[i]
        A[i] = [v / A[i][i] for v in A[i]]
        for r in range(m + 1):
            if r != i and (f := A[r][i]):
                A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    w = [A[i][m + 1] for i in range(m)]
    return w, sum(w[i] * w[j] * (R[i] ^ R[j]).bit_count() for i in range(m) for j in range(m)) / 2


class Balls:
    def __init__(self, N, n, k):
        self.N, self.n, self.k, self.known, self.centres = sorted(N), n, k, {}, {}
        level, sets = [(x,) for x in self.N], []
        while level:
            sets += level
            good = set(level)
            level = [Z for Y in level for x in self.N if x > Y[-1] and all((*Y[:i], *Y[i + 1:], x) in good for i in range(len(Y))) and self.least(Z := (*Y, x))[0] < Fraction(k, 4)]
        self.top = []
        for Y in sorted(map(frozenset, sets), key=len, reverse=True):
            if not any(Y < Z for Z in self.top):
                self.top.append(Y)
        self.at = {x: [Y for Y in self.top if x in Y] for x in self.N}
        self.most = len(self.top[0])

    def least(self, Y):
        """(radius squared, support, weights) of the least enclosing ball of Y: the largest circumscribed ball with positive weights of a subset."""
        best = Fraction(0), Y[:1], [Fraction(1)]
        for s in range(2, min(len(Y), self.n + 1) + 1):
            for R in itertools.combinations(Y, s):
                if R not in self.known:
                    b = circumball(R)
                    self.known[R] = (b[1], R, b[0]) if b and min(b[0]) > 0 else None
                if (b := self.known[R]) and b[0] > best[0]:
                    best = b
        return best

    def cover(self, points, c):
        if not points:
            return []
        if len(points) > self.most * c:
            return None
        x = min(points, key=lambda p: len(self.at[p]))
        for b in sorted(self.at[x], key=lambda b: -len(b & points)):
            if (r := self.cover(points - b, c - 1)) is not None:
                return [b, *r]
        return None

    def centre(self, Y):
        """A centre on the grid with step 1/60."""
        if Y in self.centres:
            return self.centres[Y]
        _, R, w = self.least(tuple(sorted(Y)))
        c = [round(D * sum(a for a, x in zip(w, R) if x >> i & 1)) for i in range(self.n)]
        rnd = random.Random(1)

        def worst(c):
            return max(4 * sum((D * (x >> i & 1) - a) ** 2 for i, a in enumerate(c)) for x in Y)
        for _ in range(200000):
            if worst(c) < self.k * D * D:
                break
            e = list(c)
            for i in rnd.sample(range(self.n), rnd.choice([1, 2, 2, 3])):
                e[i] = min(D, max(0, e[i] + rnd.choice([-1, 1])))
            if worst(e) <= worst(c) + rnd.choice([0, 0, 20]):
                c = e
        else:
            sys.exit("no centre on the grid")
        self.centres[Y] = c
        return c


def main():
    d, n, k, ca = sys.argv[1], *map(int, sys.argv[2:5])
    types, whole, bad = {}, {}, 0
    for f in glob.glob(os.path.join(d, f"n{n}_k{k}_o*.fam")):
        for l in open(f):
            if l.startswith("% "):
                form, origin, order = canon(N := [int(x) for x in l.split()[1].split(",")], n)
                assert image(N, origin, order) == form
                types[form] = name_of(form)
    with open(os.path.join(d, "except.fam"), "w") as f:
        for N, name in types.items():
            odd = sum(x.bit_count() & 1 for x in N)
            M = [x for x in N if (x.bit_count() & 1) == (odd > 1)]
            assert len(M) == len(N) - 1
            b, left = Balls(N, n, k), []
            for p in M:
                r = b.cover(frozenset(N) - {p}, ca)
                if r is None:
                    left.append(p)
                else:
                    f.write(f"{name} {p} {''.join(DIGITS[a] for Y in r for a in b.centre(Y))}\n")
            form, _, _ = canon(M, n)
            whole[form] = name_of(form)
            bad += len(left)
            print(f"{name}: {len(M)} + 1 points, at most {b.most} in a ball, M is of type {name_of(form)}; {len(M) - len(left)} sets N - p covered by {ca} balls, {len(left)} not", flush=True)
    with open(os.path.join(d, "whole.txt"), "w") as f:
        for M, name in whole.items():
            f.write(f"w:{name} {','.join(map(str, M))} {','.join(map(str, M))} -\n")
    print(f"claim A leaves {len(types)} types of sets, {len(whole)} problems of claim W, {bad} sets N - p not covered")
    sys.exit(bad > 0)


if __name__ == "__main__":
    main()
