"""Reduction for 14 closed balls to two elementary cases (main_grunbaum_cubes.tex).
Run with python3 -I check_closed14.py. No floating point or search libraries.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from triple_ideals import templates

V = range(1, 15)


def roles(a, b, r, e):
    for x in range(min(3, a)+1):
        for y in range(b+1):
            for u in range(b-y+1):
                d = 2*y+u  # with multiplicity
                for s in range(a-x+1):
                    excess = 28*x + 21*y + 10*u + 2*b + 7*s + e - 78
                    if not 0 <= excess <= r:
                        continue
                    loss = comb(d, 2)-y
                    if x:
                        assert d <= 5
                        if x == 1:
                            loss += (2+d)*max(0, s+d-5)
                        if x == 2:
                            loss += comb(3+d, 2) + (2+d)*s
                        if x == 3:
                            assert d <= 1
                            q, rem = divmod(11+2*d, 3)
                            loss += 3*comb(q, 2) + q*rem
                    if loss <= excess:
                        yield x, y, u, s, excess, e


def align(left, right, cost, limit):
    """Every sorted pointwise sum, with budget for the sum of local costs."""
    @cache
    def match(xs, ys, budget):
        if not xs:
            return {()}
        out = set()
        for y in set(ys):
            e = xs[0]+y
            if cost[e] <= budget:
                i = ys.index(y)
                for tail in match(xs[1:], ys[:i]+ys[i+1:], budget-cost[e]):
                    out.add(tuple(sorted((e,) + tail)))
        return out

    rows = set()
    for x in left:
        for y in right:
            rows.update(match(x, y, limit))
    match.cache_clear()
    return rows


def degree_rows(degrees, choices, r):
    zero = (0,) * 14
    if len(degrees) <= 1:
        return {degrees[0] if degrees else zero}

    def block(vectors):
        if len(vectors) == 1:
            return {vectors[0]}
        x, y = vectors
        return align({x}, {y}, [0]*(max(x)+max(y)+1), 0)

    # Put the two vectors with fewest distinct entries together for k=3.
    vectors = sorted(degrees, key=lambda v: len(set(v)))
    half = (len(vectors)+1)//2
    cost = {e: min((p[4] for p in ps), default=3*r+1) for e, ps in choices.items()}
    return align(block(vectors[:half]), block(vectors[half:]), cost, 3*r)


def profiles(degrees, b, r):
    a = 14-b-len(degrees)
    choices = {e: list(roles(a, b, r, e)) for e in range(1+sum(map(max, degrees)))}
    rows = degree_rows(degrees, choices, r)

    @cache
    def tails(row, first, x, y, u, excess):
        if min(x, y, u, excess) < 0:
            return ()
        if not row:
            return ((),) if x == y == u == excess == 0 else ()
        out = []
        e = row[0]
        for j in range(first, len(choices[e])):
            p = choices[e][j]
            X, Y, U, _, L, _ = p
            start = j if len(row) > 1 and row[1] == e else 0
            for suffix in tails(row[1:], start, x-X, y-Y, u-U, excess-L):
                out.append((p,) + suffix)
        return tuple(out)

    for row in rows:
        row = tuple(sorted(row, key=lambda e: (-len(choices[e]), e)))
        yield from tails(row, 0, a, b, 2*b, 3*r)
    tails.cache_clear()


def pair_caps(exceptional, degrees):
    caps = {(0, 0): 0}
    for family, deg in zip(exceptional, degrees):
        new = {}
        for i, j in permutations(V, 2):
            c = sum(i in t and j in t for t in family)
            for (e, f), z in caps.items():
                key = e+deg[i-1], f+deg[j-1]
                new[key] = max(new.get(key, 0), z+c)
        caps = new
    return caps


def classify(P, a, b, caps, names):
    for i, (x, y, u, s, _, e) in enumerate(P):
        d = 2*y+u
        need = sum(d + 2*Y+U + min(s, S) + caps[e, f] < 12
                   for j, (_, Y, U, S, _, f) in enumerate(P) if i != j)
        if need > d+8*x+s:
            return "pairs"
    if b == 0 and not names and P == ((1, 0, 0, 8, 6, 0),)*14:
        return "all A"
    if (b == 0 and names == ("456", "456") and
            sorted(P) == [(0, 0, 0, 12, 6, 0)]*2 + [(1, 0, 0, 6, 2, 10)]*12):
        return "two K6"
    raise AssertionError(f"unresolved profile {names}, b={b}, {P}")


def main():
    F = templates(14, "closed")
    assert {k: len(v) for k, v in F.items() if len(v) > 21} == {"189": 28, "13e": 23}
    others = [k for k in F if len(F[k]) <= 21]
    total = Counter()
    for k in range(5):
        cases = 0
        for names in combinations_with_replacement(others, k):
            exceptional = [F[key] for key in names]
            budget = 28 - sum(28-len(f) for f in exceptional)
            if budget < 0:
                continue
            degrees = [tuple(sum(i in t for t in f) for i in V) for f in exceptional]
            for b in range(budget//5+1):
                cases += 1
                counts = Counter()
                caps = None
                for P in profiles(degrees, b, budget-5*b):
                    if caps is None:
                        caps = pair_caps(exceptional, degrees)
                    assert sum(p[3] for p in P) == 8*(14-b-k)
                    counts[classify(P, 14-b-k, b, caps, names)] += 1
                if counts:
                    total.update(counts)
                    print(f"{names}, b={b}: {dict(counts)}", flush=True)
        print(f"k={k}: {cases} multisets", flush=True)
    print(f"{sum(total.values())} profiles: {dict(total)}")
    assert total == {"pairs": 5491, "all A": 1, "two K6": 1}
    print("The two remaining profiles are excluded in main_grunbaum_cubes.tex.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
