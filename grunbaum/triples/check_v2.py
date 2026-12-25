"""Reproduce the computations on triples in main_grunbaum_cubes.tex.
Run with python3 -I triples/check_v2.py (standard library, Python >= 3.10).
"""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Verification requires enabled assertions")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_open13
import check_closed14


def check_printed():
    """Read both lists directly from the manuscript, including its line breaks."""
    tex = (HERE.parent / "main_grunbaum_cubes.tex").read_text()
    for n, expected in [(13, Fraction(10, 7)), (14, Fraction(3, 2))]:
        block = tex.split(f"% begin centres {n}\n")[1].split(f"% end centres {n}\n")[0]
        words = block.replace(chr(92)*2, " ").split()
        assert len(words) == 16
        centres = []
        for word in words:
            q, *leaves = [int(ch, 16)-1 for ch in word]
            assert len(set(word)) == len(word)
            assert len(leaves) in (2, n-6)
            assert all(0 <= i < n for i in (q, *leaves))
            if len(leaves) == 2:
                other = Fraction(1, n-3)
                high = Fraction(1, 2) - other
            else:
                other = 0
                high = Fraction(2, n-6)
            centres.append([1 if i == q else high if i in leaves else other
                            for i in range(n)])
        worst = max(min(sum((x-int(i in t))**2 for i, x in enumerate(c))
                        for c in centres) for t in combinations(range(n), 3))
        assert worst == expected
        print(f"Printed cover n={n}: maximum squared distance {worst}")


def check_centres():
    """Check the number of centres, their dimensions and the worst distance."""
    expected = {(n, kind): count
                for kind, counts in [("open", (10, 13, 16, 20, 24)),
                                     ("closed", (7, 10, 13, 16, 20))]
                for n, count in enumerate(counts, start=11)}
    for row in json.loads((HERE/"covers.json").read_text()):
        n, kind = row["n"], row["kind"]
        centres = [list(map(Fraction, c.split())) for c in row["centres"]]
        assert len(centres) == expected.pop((n, kind))
        assert all(len(c) == n for c in centres)
        offsets = [(3 + sum(x*x for x in c), c) for c in centres]
        worst = max(min(offset-2*(c[i]+c[j]+c[k]) for offset, c in offsets)
                    for i, j, k in combinations(range(n), 3))
        assert 2*worst < 3 or (kind == "closed" and 2*worst == 3)
        print(f"n={n}: {len(centres)} {kind} balls, maximum squared distance {worst}")
    assert not expected


if __name__ == "__main__":
    check_printed()
    check_centres()
    check_open13.main()
    check_closed14.main()
    print("ALL TRIPLE CHECKS PASSED")
