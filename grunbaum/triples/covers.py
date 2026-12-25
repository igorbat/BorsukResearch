"""Covers of the triples of {1..n} by balls of squared radius 3/2: explicit rational centres and their check in fractions.

covers.json holds a list of {n, kind, centres}. The check computes the distance from every triple to every centre directly.

usage: python3 -I covers.py                         check covers.json
       python3 covers.py add n open|closed OUTPUT   add the cover that lcover printed to the file OUTPUT (lines BALL)
"""
import itertools
import json
import sys
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "covers.json"


def covered(n: int, kind: str, centres: Sequence[Sequence[Fraction]]) -> bool:
    def inside(t: Sequence[int], c: Sequence[Fraction]) -> bool:
        d = sum((x - (i in t)) ** 2 for i, x in enumerate(c))
        return d < Fraction(3, 2) if kind == "open" else d <= Fraction(3, 2)

    return all(len(c) == n for c in centres) and all(any(inside(t, c) for c in centres) for t in itertools.combinations(range(n), 3))


def add(n: int, kind: str, path: str) -> None:
    sys.path.insert(0, str(HERE.parent / "cubes"))
    from geom import meb

    centres = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("BALL"):
            masks = [int(x, 16) for x in line.split()[1:]]
            centres.append(meb([tuple(m >> i & 1 for i in range(n)) for m in masks])[0])
    assert centres and covered(n, kind, centres), "not a cover"
    data = [d for d in (json.loads(FILE.read_text()) if FILE.exists() else []) if (d["n"], d["kind"]) != (n, kind)]
    data.append({"n": n, "kind": kind, "centres": [" ".join(map(str, c)) for c in centres]})
    data.sort(key=lambda d: (d["kind"] != "open", d["n"]))
    FILE.write_text(json.dumps(data, indent=1) + "\n")


def main() -> None:
    if sys.argv[1:2] == ["add"]:
        add(int(sys.argv[2]), sys.argv[3], sys.argv[4])
    good = True
    for d in json.loads(FILE.read_text()):
        centres = [[Fraction(x) for x in c.split()] for c in d["centres"]]
        good &= (ok := covered(d["n"], d["kind"], centres))
        print(f"n={d['n']}: {len(centres)} {d['kind']} balls {'cover' if ok else 'DO NOT COVER'} all triples")
    print("ALL COVERS OK" if good else "SOME COVERS ARE WRONG")


if __name__ == "__main__":
    main()
