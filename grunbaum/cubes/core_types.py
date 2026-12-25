"""Types of point sets of {0,1}^n up to the isometries of the cube (permutations of the coordinates and reflections).

canon(K, n) -> (form, origin, order): form is the same tuple for isometric sets; it is the sorted image of K under
x -> the numbers whose bit j is bit order[j] of x xor origin. So the isometry between two sets of one type can be written down and checked.
usage: python3 core_types.py N FILE... [out=FILE]     lines "% 1,2,..." or "SET 1,2,...": counts the types; out=: lines "name set", one for each type
"""
import hashlib
import sys
from collections import Counter


def canon(K, n):
    K = sorted(set(K))
    best = None
    # origins with the rarest distance profile only
    prof = {p: tuple(sorted((p ^ x).bit_count() for x in K)) for p in K}
    cnt = Counter(prof.values())
    rare = min(cnt, key=lambda q: (cnt[q], q))
    for p in K:
        if prof[p] != rare:
            continue
        rows = [x ^ p for x in K]
        # colours of the columns and of the rows, refined until nothing changes
        col, row = [0] * n, [x.bit_count() for x in rows]
        while True:
            c2 = [(col[i], tuple(sorted(row[r] for r, x in enumerate(rows) if x >> i & 1))) for i in range(n)]
            ids = {v: i for i, v in enumerate(sorted(set(c2)))}
            c2 = [ids[v] for v in c2]
            r2 = [(row[r], tuple(sorted(c2[i] for i in range(n) if x >> i & 1))) for r, x in enumerate(rows)]
            ids = {v: i for i, v in enumerate(sorted(set(r2)))}
            r2 = [ids[v] for v in r2]
            if len(set(c2)) == len(set(col)) and len(set(r2)) == len(set(row)):
                break
            col, row = c2, r2
        best = search(rows, col, row, n, p, best)
    return best


def search(rows, col, row, n, p, best):
    """Individualizes the columns of the first colour class that is not a single column."""
    cls = Counter(col)
    many = sorted(c for c in cls if cls[c] > 1)
    if not many:
        order = sorted(range(n), key=lambda i: col[i])
        form = tuple(sorted(sum((x >> i & 1) << j for j, i in enumerate(order)) for x in rows))
        return (form, p, tuple(order)) if best is None or form < best[0] else best
    members = [i for i in range(n) if col[i] == many[0]]
    seen = set()
    for m in members:
        c0, r0 = [2 * c + (c == many[0] and i != m) for i, c in enumerate(col)], list(row)
        while True:
            c2 = [(c0[i], tuple(sorted(r0[r] for r, x in enumerate(rows) if x >> i & 1))) for i in range(n)]
            ids = {v: i for i, v in enumerate(sorted(set(c2)))}
            c2 = [ids[v] for v in c2]
            r2 = [(r0[r], tuple(sorted(c2[i] for i in range(n) if x >> i & 1))) for r, x in enumerate(rows)]
            ids = {v: i for i, v in enumerate(sorted(set(r2)))}
            r2 = [ids[v] for v in r2]
            done = len(set(c2)) == len(set(c0)) and len(set(r2)) == len(set(r0))
            c0, r0 = c2, r2
            if done:
                break
        key = tuple(sum((x >> i & 1) << j for j, i in enumerate(sorted(range(n), key=lambda i: c0[i]))) for x in rows) if len(set(c0)) == n else None
        if key is not None:
            key = tuple(sorted(key))
            if key in seen:
                continue
            seen.add(key)
        best = search(rows, c0, r0, n, p, best)
    return best


def name_of(form):
    return "m" + hashlib.sha256(",".join(map(str, form)).encode()).hexdigest()[:12]


def image(K, origin, order):
    return tuple(sorted(sum(((x ^ origin) >> i & 1) << j for j, i in enumerate(order)) for x in K))


def main():
    n, types, out = int(sys.argv[1]), Counter(), None
    for f in sys.argv[2:]:
        if f.startswith("out="):
            out = f[4:]
            continue
        for line in open(f):
            if line.startswith(("SET ", "% ")):
                K = [int(x) for x in line.split()[1].split(",")]
                form, p, order = canon(K, n)
                assert image(K, p, order) == form
                types[form] += 1
    if out:
        with open(out, "w") as g:
            g.writelines(f"{name_of(t)} {','.join(map(str, t))}\n" for t in sorted(types, key=lambda t: -types[t]))
    print(sum(types.values()), "sets,", len(types), "types; sizes", sorted(Counter(len(t) for t in types).items()))


if __name__ == "__main__":
    main()
