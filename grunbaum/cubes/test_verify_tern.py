"""Mutation test of verify_tern.py: python3 -I test_verify_tern.py DIR n C open|closed order
Damages certificates with at least 3 records in several ways; every damaged file must be rejected. Accepted ones are printed:
they are errors unless the damaged file is still a correct proof (check by hand)."""
import os
import random
import re
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_tern import DIGITS, Bad, Cube, verify_file  # noqa: E402

d, n, C, mode, order = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
rng, U, res, accepted = random.Random(7), Cube(n), {}, []


def check(lines, want):
    with tempfile.NamedTemporaryFile("w", suffix=".cert", delete=False) as f:
        f.writelines(lines)
    try:
        verify_file(U, f.name, want)
        return True
    except Bad:
        return False
    finally:
        os.unlink(f.name)


files = [f for f in sorted(os.listdir(d)) if f.endswith(".cert") and sum(1 for _ in open(os.path.join(d, f))) > 3]
for name in files:
    k, m, z = map(int, re.match(r"t\d+_k(\d+)_m(\d+)_z(\d+)", name).groups())
    want = (n, C, mode, k, m, z, order)
    lines = open(os.path.join(d, name)).readlines()
    assert check(lines, want), name
    for kind in ("drop_record", "drop_rep", "swap_reps", "shift_centre", "drop_ball", "header"):
        for _ in range(4):
            L, i = list(lines), rng.randrange(1, len(lines))
            p, t, data, reps = L[i].split()
            r = [] if reps == "-" else reps.split(",")
            if kind == "drop_record":
                del L[i]
            elif kind == "drop_rep" and r:
                r.pop(rng.randrange(len(r)))
                L[i] = f"{p} {t} {data} {','.join(r) or '-'}\n"
            elif kind == "swap_reps" and len(r) > 1:
                r[0], r[-1] = r[-1], r[0]
                L[i] = f"{p} {t} {data} {','.join(r)}\n"
            elif kind == "shift_centre" and t == "c":
                j = rng.randrange(len(data) // n) * n
                L[i] = f"{p} {t} {data[:j] + ''.join(DIGITS[(DIGITS.index(c) + 30) % 61] for c in data[j:j + n]) + data[j + n:]} {reps}\n"
            elif kind == "drop_ball" and t == "c":
                j = rng.randrange(len(data) // n) * n
                L[i] = f"{p} {t} {data[:j] + data[j + n:]} {reps}\n"
            elif kind == "header":
                a, b = rng.choice(((f" k={k} ", f" k={k + 1} "), (f" m={m} ", f" m={m + 1} "), (f"order={order}", "order=" + ("min" if order == "max" else "max")),
                                   (f"mode={mode}", "mode=" + ("closed" if mode == "open" else "open")), (f" C={C} ", f" C={C + 1} ")))
                L[0] = L[0].replace(a, b)
            else:
                continue
            ok = check(L, want)
            res.setdefault(kind, []).append(ok)
            if ok:
                accepted.append((name, kind, lines[i].strip(), L[i].strip() if kind != "drop_record" else "-"))
print(f"{d}: {len(files)} files;", "; ".join(f"{k} {v.count(False)}/{len(v)}" for k, v in res.items()))
for a in accepted:
    print("ACCEPTED", *a, sep="\n  ")
