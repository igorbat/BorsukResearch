"""Mutation test: every damaged certificate must be rejected (or still be a correct proof, checked by hand below)."""
import os, random, shutil, subprocess, sys, tempfile

src = sys.argv[1]
rng = random.Random(5)
DIG = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
names = [f for f in sorted(os.listdir(src)) if f.endswith(".cert") and sum(1 for _ in open(os.path.join(src, f))) > 3]
def run(lines, name):
    d = tempfile.mkdtemp()
    with open(os.path.join(d, name), "w") as f:
        f.writelines(lines)
    out = subprocess.run([sys.executable, "-I", "verify_tree.py", d], capture_output=True, text=True).stdout
    shutil.rmtree(d)
    return out.strip()
res, accepted = {}, []
for name in names:
    lines = open(os.path.join(src, name)).readlines()
    body = list(range(1, len(lines)))
    for kind in ("drop_record", "drop_rep", "swap_reps", "shift_centre", "drop_ball", "claim_open_radius", "wrong_m"):
        for _ in range(6):
            L = list(lines)
            i = rng.choice(body)
            p, k, data, reps = L[i].split()
            if kind == "drop_record":
                del L[i]
            elif kind == "drop_rep":
                if reps == "-": continue
                r = reps.split(","); r.pop(rng.randrange(len(r)))
                L[i] = f"{p} {k} {data} {','.join(r) or '-'}\n"
            elif kind == "swap_reps":
                r = reps.split(",")
                if len(r) < 2: continue
                r[0], r[-1] = r[-1], r[0]
                L[i] = f"{p} {k} {data} {','.join(r)}\n"
            elif kind == "shift_centre":
                if k != "c": continue
                n = int(L[0].split()[1][2:]); j = rng.randrange(len(data) // n) * n
                data = data[:j] + "".join(DIG[(DIG.index(c) + 30) % 61] for c in data[j:j + n]) + data[j + n:]
                L[i] = f"{p} {k} {data} {reps}\n"
            elif kind == "drop_ball":
                if k != "c": continue
                n = int(L[0].split()[1][2:]); j = rng.randrange(len(data) // n) * n
                L[i] = f"{p} {k} {data[:j] + data[j + n:]} {reps}\n"
            elif kind == "claim_open_radius":
                L[0] = L[0].replace("k=" + L[0].split("k=")[1].split()[0], "k=" + str(int(L[0].split("k=")[1].split()[0]) - 1), 1)
            elif kind == "wrong_m":
                m = int(L[0].split(" m=")[1].split()[0]); L[0] = L[0].replace(f" m={m}", f" m={m-1}")
            out = run(L, name)
            res.setdefault(kind, []).append(out.split()[0])
            if out.split()[0] != "INVALID":
                accepted.append((name, kind, lines[i].strip(), L[i].strip()))
for k, v in res.items():
    print(f"{k:20s} rejected {v.count('INVALID')}/{len(v)}")
for a in accepted:  # not an error by itself: the lost points may lie in the excluded orbits, check by hand
    print("ACCEPTED", *a, sep="\n  ")
