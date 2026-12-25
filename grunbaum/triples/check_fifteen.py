"""15 closed balls on 14 points: exclude 15 A or 14 A and one B.
The reduction and completeness proof are in triples/fifteen.md.
"""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product


def subsets(vertices, colors):
    """One subset per orbit of permutations preserving vertex colors."""
    groups = {}
    for i in sorted(vertices):
        groups.setdefault(colors[i], []).append(i)
    for sizes in product(*(range(len(g)+1) for g in groups.values())):
        yield {i for g, m in zip(groups.values(), sizes) for i in g[:m]}


def graphs(deg):
    """Arc i -> j means i omits j. Each triple needs a vertex omitting neither
    of the others. The outdegrees are prescribed, the indegrees are free."""
    n = len(deg)
    out = [set() for _ in deg]

    def visit(U, d, colors, ban, no_both):
        if not U:
            assert tuple(map(len, out)) == deg
            assert all(any(not out[i].intersection(t) for i in t)
                       for t in combinations(range(n), 3))
            yield tuple(frozenset(o) for o in out)
            return
        r = len(U)
        if any(d[i] < 0 or d[i]+len(ban[i] & U) >= r for i in U):
            return
        if sum((r-1-d[i])*(r-2-d[i]) for i in U) < r*(r-1)*(r-2)//3:
            return
        if r == n:
            # Some vertex has indegree at least the average.
            roots = [deg.index(t) for t in sorted(set(deg))]
        else:
            roots = [max(U, key=lambda i: (len(ban[i] & U), d[i], i))]
        for q in roots:
            V = U - {q}
            for O in subsets(V - ban[q], colors):
                if len(O) != d[q]:
                    continue
                split = {i: (colors[i], i in O) for i in V}
                cand = {i for i in V if d[i] and q not in ban[i]
                        and not (i in O and i in no_both[q])}
                for I in subsets(cand, split):
                    if r == n and len(I)*n < sum(deg):
                        continue
                    if O & I and len(I) > 1:
                        continue
                    new_ban = {i: ban[i] | ((I if i in O else I & O) - {i}) for i in V}
                    new_d = {i: d[i] - (i in I) for i in V}
                    if any(new_d[i]+len(new_ban[i] & V) >= r-1 for i in V):
                        continue
                    out[q].update(O)
                    for i in I:
                        out[i].add(q)
                    yield from visit(V, new_d, {i: (split[i], i in I) for i in V},
                                     new_ban, {i: no_both[i] | (V if i in O else O) for i in V})
                    for i in I:
                        out[i].remove(q)
                    out[q].difference_update(O)

    empty = [set() for _ in deg]
    yield from visit(set(range(n)), deg, deg, empty, empty)


def sequences(n, minimum, total):
    for d in combinations_with_replacement(range(minimum, 6), n):
        if sum(d) == total and (n != 8 or d[1] >= 2):
            yield d


@cache
def neighbourhoods(n, kind, edges):
    """Possible neighbourhoods of a further point p for one special centre.
    The base has n vertices. Only edges inside the base are prescribed.
    We return inclusion upper bounds, ignoring all points besides base and p.
    """
    V = frozenset(range(n))
    if kind == "B":
        if any(all(i in e for e in edges) for i in V):
            return (V,)  # p can itself be a heavy neighbour
        return tuple(frozenset(s) for s in combinations(V, 2)
                     if all(i in s or j in s for i, j in edges))
    # First member of AA or BA, then one A covering the residual edges.
    size = 8 if kind == "AA" else 2
    result = set()
    for first_has_p in (False, True):
        for selection in combinations(V, size - first_has_p):
            S = frozenset(selection)
            if kind == "AA":
                rem = [e for e in edges if not (e[0] in S and e[1] in S)]
            else:
                rem = [e for e in edges if e[0] not in S and e[1] not in S]
            required = frozenset(i for e in rem for i in e)
            if len(required) > 8:
                continue
            if first_has_p and kind == "BA":
                return (V,)
            # In B, even a non-distinguished p sees both heavy neighbours.
            first = S if first_has_p or kind == "BA" else frozenset()
            if len(required) == 8:
                result.add(first)
            else:
                # Enlarge the second neighbourhood by including p and
                # completing the other seven positions arbitrarily.
                for extra in combinations(V-required, 7-len(required)):
                    result.add(first | required | frozenset(extra))
    return tuple(result)


def extensions(G, kinds, need):
    t = len(G)
    base = set(range(t+2))  # two indices without centres
    choices = [list(combinations(range(len(kinds)), len(row)-(5-len(kinds)))) for row in G]
    for selected in product(*choices):
        if any(sum(j in s for s in selected) < m for j, m in enumerate(need)):
            continue
        options = []
        for j, kind in enumerate(kinds):
            absent = {i for i in range(t) if j not in selected[i]}
            edges = set(combinations(sorted(absent | {t, t+1}), 2))
            for i, row in enumerate(G):
                for k in row & absent:
                    edges.add((min(i, k), max(i, k)))
            adj = neighbourhoods(t+2, kind, tuple(sorted(edges)))
            if not adj:
                yield "one centre"
                break
            options.append(adj)
        else:
            for j, k in combinations(range(len(kinds)), 2):
                want = base - {i for i in range(t) if j in selected[i] and k in selected[i]}
                if not any(want <= x | y for x in options[j] for y in options[k]):
                    yield "pair of centres"
                    break
            else:
                raise AssertionError((G, kinds, selected))


def main():
    # Positive controls: cyclic omissions of the next r among 3r+1 vertices.
    for r in (2, 3, 4):
        assert next(graphs((r,)*(3*r+1)), None) is not None
    for t, lo, total in [(13, 4, 53), (12, 4, 48), (12, 3, 49), (11, 3, 39),
                         (10, 2, 34), (10, 3, 32), (9, 2, 27), (8, 1, 24)]:
        rows = list(sequences(t, lo, total))
        for d in rows:
            assert next(graphs(d), None) is None, d
        print(f"t={t}, min={lo}, sum={total}: {len(rows)} degree sequences excluded", flush=True)

    for t, totals, kinds, need in [(9, (25, 26), ("AA", "AA", "BA"), (3, 3, 1)),
                                   (8, (21, 22, 23), ("B", "AA", "AA", "AA"), (7, 2, 2, 2))]:
        rejected = Counter()
        found = 0
        for total in totals:
            for d in sequences(t, 5-len(kinds), total):
                for G in graphs(d):
                    found += 1
                    rejected.update(extensions(G, kinds, need))
        if t == 9:
            assert found == 890 and rejected == {"one centre": 9721, "pair of centres": 36}
        else:
            assert found == 11 and rejected == {"pair of centres": 93}
        print(f"t={t}: {found} graph visits, assignments excluded by {dict(rejected)}")
    print("PROVED: neither 15 A nor 14 A and one B cover the triples on 14 points")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
