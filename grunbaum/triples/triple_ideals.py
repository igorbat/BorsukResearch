"""Exact outer templates for one ball on a layer of triples. Standard library only."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path


def below(t, g):
    return all(i <= j for i, j in zip(t, g))


def generators(family):
    top = sorted(t for t in family if not any(t != g and below(t, g) for g in family))
    return " ".join("".join(format(i, "x") for i in t) for t in top)


def templates(n, kind):
    # The original files were generated one dimension higher. Check that
    # all generators and all support points already belong to [n].
    assert (n, kind) in ((13, "open"), (14, "closed"))
    path = Path(__file__).with_name(f"n{n+1}_w3_{kind}.json")
    data = json.loads(path.read_text())
    assert (data["n"], data["w"], data["kind"]) == (n+1, 3, kind)
    triples = frozenset(combinations(range(1, n + 1), 3))
    bad = []
    for row in data["bad"]:
        g = frozenset(map(tuple, row["sets"]))
        measure = [(tuple(t), Fraction(p)) for t, p in row["weights"]]
        assert g <= triples and sum(p for _, p in measure) == 1
        for t, p in measure:
            assert p > 0 and t in triples and any(below(t, x) for x in g)
        norm = sum(sum(p for t, p in measure if i in t)**2 for i in range(1, n + 1))
        assert 2*norm < 3 or (kind == "open" and 2*norm == 3)
        bad.append(g)

    # A linear extension of the partial order. Earlier decisions are final.
    order = sorted(triples, key=lambda t: (sum(t), t))
    down = {t: frozenset(s for s in triples if s != t and below(s, t)) for t in order}
    order = [t for t in order if not any(g <= down[t] | {t} for g in bad)]
    # Build every ideal exactly once, by the index of the next included triple.
    ideals = []

    def visit(first, f):
        ideals.append(f)
        for j in range(first, len(order)):
            t = order[j]
            if down[t] <= f and not any(g <= f | {t} for g in bad):
                visit(j + 1, f | {t})

    visit(0, frozenset())
    maximal = []
    for f in sorted(ideals, key=len, reverse=True):
        if not any(f <= other for other in maximal):
            maximal.append(f)
    print(f"n={n}, {kind}: {len(bad)} witnesses, {len(ideals)} ideals, "
          f"{len(maximal)} maximal templates")
    result = {generators(f): f for f in maximal}
    verify_structure(n, triples, result, (len(bad), len(ideals), len(maximal)))
    return result


def verify_structure(n, triples, families, counts):
    """Check the two large types and all rows used in the edge lemma."""
    assert counts == ((41, 228, 19) if n == 13 else (44, 362, 17))
    assert len(families) == counts[2]
    h = n - 6
    cap = h*(h-1)//2
    top = format(n, "x")
    assert max(map(len, families.values())) == cap
    assert families["178" if n == 13 else "189"] == {
        t for t in triples if t[0] == 1 and t[2] <= h+1}
    assert families["13"+top] == {t for t in triples if t[0] == 1 and t[1] <= 3}
    if n == 14:
        assert families["456"] == {t for t in triples if t[2] <= 6}

    tails = {}
    for name, family in families.items():
        edges = {t[:2] for t in family if t[2] == n}
        if edges:
            outside = sum(t[:2] not in edges for t in family)
            tails[name] = edges, outside
            assert 2*outside <= cap*(2-len(edges))
    assert tails == {"13"+top: ({(1, 2), (1, 3)}, 0),
                     "12"+top+" 156": ({(1, 2)}, 6),
                     "12"+top+" 235": ({(1, 2)}, 4)}
    print(f"  one-ball bound {cap}, boundary rows {tails}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for args in [(13, "open"), (14, "closed")]:
        for name, family in templates(*args).items():
            print(f"{len(family):2}  {name}")
