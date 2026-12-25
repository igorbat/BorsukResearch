"""Compares verify_iso.py with naive_iso.py on the files of a directory and on randomly damaged copies of them.

usage: python3 test_verify_iso.py DIR n C open|closed [bool] [copies per file] [seed]
A disagreement in the direction "verify_iso accepts, naive_iso rejects" would mean an unsound verifier.
"""
import glob
import os
import random
import re
import sys
import tempfile

import naive_iso
import verify_iso as V


def verdict(cube, path, n, C, mode, boolean):
    head = open(path).readline()
    k, m = (int(v) for v in re.search(r"_k(\d+)_m(\d+)", path).groups())
    if boolean:
        roots = V.boolean_roots(cube, k)
    else:
        roots = V.ternary_roots(cube, k, re.search(r"order=(\w+)", head).group(1) if "order=" in head else "max")
    name = os.path.basename(path)[:-5]
    for nm, m, S0, A0, need, sw in roots:
        if nm == name:
            expect = dict(n=str(n), amax=str(cube.q - 1), k=str(k), m=str(m), C=str(C), mode=mode, sw=str(sw), S0=",".join(map(str, S0)))
            try:
                V.Tree(cube, path, S0, A0, need, k, C, mode, expect, sw).verify()
                return "ok"
            except (V.Bad, KeyError, ValueError, IndexError) as e:
                return str(e) or type(e).__name__
    return "no root"


def damage(lines, rnd, size):
    lines = list(lines)
    what = rnd.choice(["drop_rep", "swap_reps", "other_rep", "drop_ball", "shift", "iso", "drop_record"])
    i = rnd.randrange(1, len(lines))
    f = lines[i].split()
    reps = [] if f[3] == "-" else f[3].split(",")
    if what == "iso":
        lines[0] = re.sub(r" iso=\d+", "", lines[0]) + rnd.choice(["", " iso=2", " iso=3", " iso=4", " iso=6"])
    elif what == "drop_record":
        del lines[i]
    elif what in ("drop_rep", "swap_reps", "other_rep") and reps:
        j = rnd.randrange(len(reps))
        if what == "drop_rep":
            del reps[j]
        elif what == "swap_reps":
            rnd.shuffle(reps)
        else:
            reps[j] = str(rnd.randrange(size))
        lines[i] = " ".join(f[:3] + [",".join(reps) or "-"])
    elif f[1] == "c":
        a = list(f[2])
        if what == "drop_ball":
            a = a[len(a) // 4:]
        else:
            j = rnd.randrange(len(a))
            a[j] = V.DIGITS[(V.VAL[a[j]] + rnd.choice([-3, -1, 1, 3])) % 60]
        lines[i] = " ".join([f[0], "c", "".join(a) or "-", f[3]])
    return what, lines


def main():
    d, n, C, mode = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    boolean, rest = "bool" in sys.argv, [int(a) for a in sys.argv[5:] if a.isdigit()]
    copies, rnd = rest[0] if rest else 3, random.Random(rest[1] if len(rest) > 1 else 1)
    cube = V.Cube(n, 2 if boolean else 3)
    stat, bad, weaker = {}, 0, 0
    with tempfile.TemporaryDirectory() as tmp:
        for path in sorted(glob.glob(os.path.join(d, "*.cert"))):
            lines = open(path).read().split("\n")[:-1]
            for c in range(copies + 1 if len(lines) > 1 else 1):  # a file without records has nothing to damage
                what, new = ("intact", lines) if c == 0 else damage(lines, rnd, cube.size)
                g = os.path.join(tmp, os.path.basename(path))
                with open(g, "w") as h:
                    h.write("\n".join(new) + "\n")
                try:
                    slow = naive_iso.check(g, n, C, mode, boolean)
                except (KeyError, ValueError, IndexError) as e:
                    slow = type(e).__name__
                fast = verdict(cube, g, n, C, mode, boolean)
                s = stat.setdefault(what, [0, 0, 0])
                s[0] += 1
                s[1] += fast == "ok"
                s[2] += slow == "ok"
                if (fast == "ok") != (slow == "ok"):
                    bad += fast == "ok"
                    weaker += slow == "ok"
                    print("DIFFERENT", os.path.basename(path), what, "| verify_iso:", fast, "| naive:", slow)
    for w, (a, b, c) in sorted(stat.items()):
        print(f"{w}: {a} files, accepted by verify_iso {b}, by naive_iso {c}")
    print(f"verify_iso accepts what naive_iso rejects: {bad}; the opposite: {weaker}")


if __name__ == "__main__":
    main()
