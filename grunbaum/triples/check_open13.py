"""No 14 open balls of squared radius 3/2 cover all triples on 13 points.
Run: python3 -I check_open13.py. See main_grunbaum_cubes.tex.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from triple_ideals import templates

V = range(1, 14)


def exception_data(exceptional):
    """All sorted degree sums. Separately, the largest pair degree for each
    ordered pair of degree sums, allowing fresh placements for each pair."""
    rows = {(0,) * 13}
    caps = {(0, 0): 0}
    for family in exceptional:
        degree = {i: sum(i in t for t in family) for i in V}

        @cache
        def align(xs, ys):
            if not xs:
                return {()}
            return {tuple(sorted((xs[0]+y,) + tail))
                    for y in set(ys)
                    for tail in align(xs[1:], ys[:ys.index(y)] + ys[ys.index(y)+1:])}

        rows = {row for xs in rows for row in align(xs, tuple(degree.values()))}
        new = {}
        for i, j in permutations(V, 2):
            c = sum(i in t and j in t for t in family)
            for (e, f), z in caps.items():
                key = e+degree[i], f+degree[j]
                new[key] = max(new.get(key, 0), z+c)
        caps = new
    return rows, caps


def roles(a, b, r, e):
    # x A-centres, y B-centres, u B-leaf roles, s memberships in A-sets S.
    for x in range(min(2, a)+1):  # three K7s already waste at least nine
        for y in range(b+1):
            for u in range(b-y+1):
                d = 2*y+u
                for s in range(a-x+1):
                    excess = 21*x + 19*y + 9*u + 2*b + 6*s + e - 66
                    if not 0 <= excess <= r:
                        continue
                    loss = comb(d, 2) - y
                    if x:
                        assert d <= 5
                    if x == 1:
                        loss += (1+d)*max(0, s+d-5)
                    if x == 2:
                        loss += comb(d+2, 2) + (1+d)*s
                    if loss <= excess:
                        yield x, y, u, s, excess, e


def profiles(rows, a, b, r):
    choices = {e: list(roles(a, b, r, e)) for e in {v for row in rows for v in row}}

    def children(row, first, x, y, u, excess, wedges):
        e = row[0]
        for i in range(first, len(choices[e])):
            p = choices[e][i]
            X, Y, U, _, L, _ = p
            start = i if len(row) > 1 and row[1] == e else 0
            yield p, (row[1:], start, x-X, y-Y, u-U, excess-L, wedges-comb(2*Y+U, 2))

    @cache
    def possible(row, first, x, y, u, excess, wedges):
        if min(x, y, u, excess, wedges) < 0:
            return False
        if not row:
            return x == y == u == excess == 0
        return any(possible(*child) for _, child in children(row, first, x, y, u, excess, wedges))

    def emit(state, prefix):
        if not state[0]:
            yield prefix
            return
        for p, child in children(*state):
            if possible(*child):
                yield from emit(child, prefix+(p,))

    for row in rows:
        # Equal e's come together. The order among distinct e's only affects speed.
        row = tuple(sorted(row, key=lambda e: (-len(choices[e]), e)))
        root = row, 0, a, b, 2*b, 3*r, 3*(b+r)//2
        if possible(*root):
            yield from emit(root, ())
    possible.cache_clear()


def obstruction(P, a, caps, last):
    for i, (x, y, u, s, _, e) in enumerate(P):
        d = 2*y+u
        required = sum(d + 2*Y+U + min(s, S) + caps[e, f] < 11
                       for j, (_, Y, U, S, _, f) in enumerate(P) if i != j)
        if required > d + 7*x + s:
            return "pairs"
    # Edges are oriented from the B-centre. Use only heads of indegree
    # one: no third centre can send an edge to each end of such an edge.
    for receiver, number in Counter(P).items():
        _, y, u, s, l, _ = receiver
        if u != 1:
            continue
        d = 2*y+u
        capacity = sum(2*Y for _, Y, U, S, L, _ in P
                       if max(0, d+2*Y+U-3) + max(0, s+S-a) <= min(l, L))
        if capacity < number:
            last[sum(p[1] for p in P), receiver, number, capacity] += 1
            return "incoming"
    raise AssertionError(f"unresolved profile {P}")


def main():
    F = templates(13, "open")
    assert {name: len(f) for name, f in F.items() if len(f) > 18} == {"178": 21, "13d": 21}
    others = [name for name, f in F.items() if 13 <= len(f) <= 18]
    total = Counter()
    last = Counter()
    for k in range(3):
        for names in combinations_with_replacement(others, k):
            r = 8 - sum(21-len(F[name]) for name in names)
            if r < 0:
                continue
            rows, caps = exception_data([F[name] for name in names])
            counts = Counter()
            for b in range(15-k):
                q, rem = divmod(4*b, 13)
                if 2*(13*comb(q, 2) + rem*q) > 3*(r+b):
                    continue
                a = 14-b-k
                for P in profiles(rows, a, b, r):
                    assert sum(p[3] for p in P) == 7*a
                    counts[obstruction(P, a, caps, last)] += 1
            total.update(counts)
            print(f"{str(names):34} r={r} rows={len(rows):4} "
                  f"pairs={counts['pairs']:5} incoming={counts['incoming']}")
    print(f"{sum(total.values())} profiles, rejected by {dict(total)}")
    print("Last five profiles:", dict(last))
    assert last == {(5, (0, 1, 1, 5, 2, 0), 5, 0): 3,
                    (6, (0, 1, 1, 5, 4, 0), 5, 2): 1,
                    (6, (0, 1, 1, 5, 4, 0), 4, 0): 1}
    assert total == {"pairs": 18883, "incoming": 5}
    print("PROVED: g(T_13) >= 15")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
