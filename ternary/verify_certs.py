"""Независимая проверка корневых сертификатов hell_driver v2/v3 (certs/*.col).

Линза кейса строится заново из определений, без кода движка: старт s = (0^d, (-1)^(n-d)),
вершина типа t = (z1,a0,a1), линза = {w ∉ base: 0 < dist²(w,b) ≤ k2 для b из base, num_zeros(w) ≥ d,
при parity=1 ещё num_zeros(w) ≡ d (mod 2)} без соседей старта исключённых типов.
v3 (excl2=1 в заголовке): исключение усиленное — w выкидывается, если с какой-то вершиной базы b на
dist² == k2 образует ребро исключённого типа, считая тип относительно конца с d нулями (b или w).
Сертификат принят, если его вершины ровно base ∪ линза, цвета в 1..n+1 и ни одна пара на dist² == k2
не одноцветна.
usage: python3 -I verify_certs.py <cert.col | certs-dir> ...
"""
import itertools
import os
import re
import sys


def decode(v, n):
    return tuple(((v // 3 ** i) % 3) - 1 for i in range(n))


def dist2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b))


def parse_type(s):
    return tuple(map(int, s.strip("()").split(",")))


def expected_vertices(n, d, k2, t, excl, parity, excl2=False):
    s = tuple([0] * d + [-1] * (n - d))
    base = [s]
    if t is not None:
        z1, a0, a1 = t
        c = [-1] * n
        for i in range(d):
            c[i] = 1 if i < z1 else 0
        for i in range(a0):
            c[d + i] = 0
        for i in range(a1):
            c[d + a0 + i] = 1
        base.append(tuple(c))

    def ntype(w):
        return (sum(1 for i in range(d) if w[i] != 0),
                sum(1 for i in range(d, n) if w[i] == 0),
                sum(1 for i in range(d, n) if w[i] == 1))

    def gtype(u, w):  # тип ребра (u, w) относительно u
        return (sum(1 for i in range(n) if u[i] == 0 and w[i] != 0),
                sum(1 for i in range(n) if u[i] != 0 and w[i] == 0),
                sum(1 for i in range(n) if u[i] != 0 and w[i] == -u[i]))

    def early2(w):
        return any(dist2(w, b) == k2 and ((b.count(0) == d and gtype(b, w) in excl) or
                                          (w.count(0) == d and gtype(w, b) in excl)) for b in base)

    lens = set()
    for w in itertools.product((-1, 0, 1), repeat=n):
        if w in base or w.count(0) < d:
            continue
        if parity and (w.count(0) - d) % 2:
            continue
        if not all(0 < dist2(w, b) <= k2 for b in base):
            continue
        if dist2(w, s) == k2 and ntype(w) in excl:
            continue
        if excl2 and early2(w):
            continue
        lens.add(w)
    return base, lens


def check(path):
    head, rows = [], []
    for line in open(path):
        (head if line.startswith("#") else rows).append(line)
    h = " ".join(head)
    n, d, k2 = (int(re.search(rf"\b{key}=(\d+)", h).group(1)) for key in ("n", "d", "k2"))
    ts = re.search(r"\btype=(\S+)", h).group(1)
    t = None if ts == "single" else parse_type(ts)
    ex = re.search(r"\bexcl=(\S+)", h).group(1)
    excl = set() if ex == "none" else {parse_type(e) for e in ex.split("+")}
    parity = re.search(r"\bparity=(\d)", h).group(1) == "1"
    m2 = re.search(r"\bexcl2=(\d)", h)
    excl2 = bool(m2) and m2.group(1) == "1"

    col = {}
    for line in rows:
        v, c = map(int, line.split())
        if v in col:
            return f"INVALID duplicate vertex {v}"
        col[decode(v, n)] = c
    base, lens = expected_vertices(n, d, k2, t, excl, parity, excl2)
    want = set(base) | lens
    if set(col) != want:
        return f"INVALID vertex set: missing {len(want - set(col))}, extra {len(set(col) - want)}"
    if any(not 1 <= c <= n + 1 for c in col.values()):
        return "INVALID colour outside 1..n+1"
    verts = list(col)
    bad = sum(1 for i in range(len(verts)) for j in range(i + 1, len(verts))
              if col[verts[i]] == col[verts[j]] and dist2(verts[i], verts[j]) == k2)
    if bad:
        return f"INVALID {bad} monochromatic diametral pairs"
    return f"VALID |U|={len(verts)} colours={len(set(col.values()))}" + (" excl2" if excl2 else "")


def main():
    files = []
    for a in sys.argv[1:]:
        files += sorted(os.path.join(a, f) for f in os.listdir(a) if f.endswith(".col")) if os.path.isdir(a) else [a]
    bad = 0
    for f in files:
        r = check(f)
        bad += not r.startswith("VALID")
        print(f"{os.path.basename(f)}: {r}")
    print(f"checked {len(files)}, invalid {bad}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
