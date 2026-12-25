"""The list of problems for claim J: DIR/special.txt, lines "name M T R" for the engine (T: points of V, R: points that V does not contain).

The special sets are read from DIR/*.fam (lines "% ...") and from DIR/special_extra.txt (lines "name M ..."). A set that is named on the command line is divided
into cases by its symmetries, down to groups of at most `least` elements or `depth` removed points; the points of the division go to DIR/joint.split. verify_parity.py
computes the orbits again.
usage: python3 split_joint.py DIR n [least=1] [depth=4] [NAME ...]
"""
import glob
import os
import sys
from collections import Counter

from core_types import canon, image, name_of
from verify_parity import cases, read_split, symmetries


def divide(M, n, least, depth):
    """path -> point: the largest orbit in M first."""
    G, todo, split = symmetries(M, n), [("", (), frozenset())], {}
    while todo:
        path, T, R = todo.pop()
        H = [g for g in G if set(g[list(T)].tolist()) == set(T) and set(g[list(R)].tolist()) == R]
        left = [x for x in M if x not in T and x not in R]
        if len(H) <= least or len(R) >= depth or not left:
            continue
        orbits = Counter(min(int(g[x]) for g in H) for x in left)
        p, size = max(orbits.items(), key=lambda t: (t[1], -t[0]))
        if size == 1:
            continue
        split[path] = p
        O = {int(g[p]) for g in H}
        todo += [(path + "1", (*T, *sorted(O)), R), (path + "0", T, R | {p})]
    return split


def main():
    d, n = sys.argv[1], int(sys.argv[2])
    opt, names = dict(a.split("=") for a in sys.argv[3:] if "=" in a), [a for a in sys.argv[3:] if "=" not in a]
    sets, types = set(), {}
    for f in glob.glob(os.path.join(d, "*_h.fam")):
        sets |= {l.split()[1] for l in open(f) if l.startswith("% ")}
    if os.path.exists(f := os.path.join(d, "special_extra.txt")):
        sets |= {l.split()[1] for l in open(f)}
    for l in sets:
        form, origin, order = canon(M := [int(x) for x in l.split(",")], n)
        assert image(M, origin, order) == form
        types[name_of(form)] = form
    split = read_split(d)
    for a in names:
        split[a] = divide(types[a], n, int(opt.get("least", 1)), int(opt.get("depth", 4)))
    with open(os.path.join(d, "joint.split"), "w") as f:
        f.writelines(f"{a} {p or '/'} {x}\n" for a, s in split.items() for p, x in s.items())
    count = 0
    with open(os.path.join(d, "special.txt"), "w") as f:
        for a, M in sorted(types.items(), key=lambda t: (len(t[1]), t[0])):
            for path, T, R in cases(M, n, split.get(a, {})):
                f.write(f"{a}{':' * bool(path)}{path} {','.join(map(str, M))} {','.join(map(str, T)) or '-'} {','.join(map(str, sorted(R))) or '-'}\n")
                count += 1
    print(f"{len(sets)} sets, {len(types)} types, {count} problems; divided: {', '.join(f'{a} into {len(s) + 1}' for a, s in split.items()) or 'none'}")


if __name__ == "__main__":
    main()
