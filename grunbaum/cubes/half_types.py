# half_types.py n k OUT: the balls of squared radius k/4 whose centres have the coordinates 0, 1/2, 1 (up to symmetry), a of them 1 and b of them 1/2 with b = k mod 4:
# then all squared distances to integer points are k/4 minus an integer, no part of the radius is lost. The format is that of ball_types.cpp (centres in [0, 1], 1 = the middle
# of {-1,0,1}).
import sys
from math import comb, factorial

n, k, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rows = []
for a in range(n + 1):
    for b in range(n + 1 - a):
        if (b - k) % 4: continue
        d = {0: 1}  # 4 |x - c|^2 -> number of points
        for c in [2] * a + [1] * b + [0] * (n - a - b):
            e = {}
            for s, m in d.items():
                for x in (-1, 0, 1):
                    t = s + (2 * x - c) ** 2
                    if t <= k: e[t] = e.get(t, 0) + m
            d = e
        size = sum(d.values())
        if size: rows.append((size, factorial(n) // factorial(a) // factorial(b) // factorial(n - a - b) * 2 ** (a + b), [0.0] * a + [0.5] * b + [1.0] * (n - a - b)))
rows.sort(reverse=True)
with open(out, "w") as f:
    for s, o, c in rows: f.write("%d %d %.6f %s\n" % (s, o, k / 4, " ".join("%.5f" % t for t in c)))
print("k=%d:" % k, " ".join("%d(%s)" % (s, ",".join(("1" if t == 0 else "h") for t in c if t < 1)) for s, o, c in rows[:9]))
