"""Checks that the layer of weight w of {0,1}^n is not covered by n + 1 balls of its own diameter. Integers and fractions only.

V = all w-subsets of {1..n}, n >= 2w, as 0/1-vectors: diam^2 V = 2w, so the balls have radius^2 w/2.

Let F be the family of all w-sets in one ball with centre c. Permute the coordinates so that c_1 >= c_2 >= ... >= c_n. Then F is shifted: if x is in F and
y comes from x by replacing an element by a smaller one that is not in x, then |y - c| <= |x - c|, and y is in F. The closure of some sets = all sets that
come from them by such steps = all sets that are <= one of them position by position.

A bad family of the certificate is a list of sets with a distribution l on the closure of these sets. Let p be the mean of l. For every c
    sum l(x) |x - c|^2 = w - 2 <c, p> + |c|^2 >= w - |p|^2.
If |p|^2 < w/2 (closed balls) or |p|^2 <= w/2 (open balls), the closure does not lie in one ball. So F does not contain all the sets of a bad family.
This program checks the distributions and computes the largest number N of sets in a shifted family that contains no bad family. A cover of V needs
at least C(n, w) / N balls.

usage: python3 -I check_layer.py FILE
"""
import itertools
import json
import math
import sys
from collections.abc import Sequence
from fractions import Fraction

W = tuple[int, ...]


def below(x: Sequence[int], y: Sequence[int]) -> bool:
    return all(a <= b for a, b in zip(x, y))


def largest(sets: Sequence[W], bad: Sequence[frozenset[W]]) -> int:
    """The largest shifted family without a bad one. Sets are decided from the largest down: 'x is not in F' or 'x and all below it are in F'."""
    order = sorted(sets, key=lambda s: (sum(s), s))
    down = {x: frozenset(y for y in order if below(y, x)) for x in order}
    best = 0

    def go(inside: frozenset[W], open_: Sequence[W]) -> None:
        nonlocal best
        if any(b <= inside for b in bad):
            return
        best = max(best, len(inside))
        if len(inside) + len(open_) <= best:
            return
        *others, x = open_
        go(inside | down[x], [y for y in others if y not in down[x]])
        go(inside, others)

    go(frozenset(), order)
    return best


def main() -> None:
    data = json.load(open(sys.argv[1]))
    n, w, kind = data["n"], data["w"], data["kind"]
    assert kind in ("open", "closed") and n >= 2 * w
    sets = list(itertools.combinations(range(1, n + 1), w))
    bad = []
    for b in data["bad"]:
        gens = [tuple(s) for s in b["sets"]]
        weights = [(tuple(s), Fraction(v)) for s, v in b["weights"]]
        assert all(g in sets for g in gens) and all(s in sets and v > 0 for s, v in weights)
        assert sum(v for _, v in weights) == 1
        assert all(any(below(s, g) for g in gens) for s, _ in weights), "a set outside the closure"
        norm = sum(sum(v for s, v in weights if i in s) ** 2 for i in range(1, n + 1))
        assert norm < Fraction(w, 2) or (kind == "open" and norm == Fraction(w, 2)), "the distribution proves nothing"
        bad.append(frozenset(gens))
    N = largest(sets, bad)
    need = -(-len(sets) // N)
    print(f"{len(bad)} bad families checked; one {kind} ball contains at most {N} of the {len(sets)} sets")
    print(f"{'PROVED' if need > n + 1 else 'NOTHING PROVED'}: the layer of weight {w} of {{0,1}}^{n} (squared diameter {2 * w}, {math.comb(n, w)} points) needs at least "
          f"{need} {kind} balls of its diameter; n + 1 = {n + 1}")


if __name__ == "__main__":
    main()
