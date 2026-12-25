"""Exact decision: can a finite set of integer points be covered by C balls (closed or open) of squared radius R2?

Partition formulation solved by SAT with lazily generated constraints (CEGAR): the variable x[v][j] puts point v into
class j; every point gets exactly one class; two points that cannot share a ball (squared distance > 4 R2, or = 4 R2
for open balls) never share a class. After each model the minimum enclosing ball of every class is computed exactly;
a class that does not fit yields a minimal violating subset T (at most dim + 1 points), and the clause "T is not
monochromatic" is added for every class. UNSAT therefore proves that no cover exists (every added clause is a
necessary condition); SAT with all classes fitting gives a cover with exact rational centres.
"""
import os
import subprocess
import tempfile

from geom import dist2, does_not_fit, meb, violating_subset

KISSAT = os.environ.get("KISSAT", "kissat")  # path of the solver
WORK_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build")


def _solve(nvars, clauses, time_limit):
    os.makedirs(WORK_DIR, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".cnf", dir=WORK_DIR, delete=False) as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        f.writelines(" ".join(map(str, c)) + " 0\n" for c in clauses)
        path = f.name
    try:
        args = [KISSAT, "-q", path] + ([f"--time={time_limit}"] if time_limit else [])
        out = subprocess.run(args, capture_output=True, text=True)
    finally:
        os.unlink(path)
    if out.returncode == 20:
        return None
    if out.returncode != 10:
        raise TimeoutError(f"kissat returned {out.returncode}")
    model = set()
    for line in out.stdout.splitlines():
        if line.startswith("v "):
            model.update(x for x in map(int, line[2:].split()) if x > 0)
    return model


def cover(points, C, R2, open_ball, time_limit=None, max_rounds=100000):
    """Returns (classes, centres) of a cover by at most C balls, or None if none exists.

    Raises TimeoutError if a solver call hits the time limit. `stats` of the last call: cover.stats."""
    N = len(points)
    var = lambda v, j: v * C + j + 1
    clauses = []
    for v in range(N):
        clauses.append([var(v, j) for j in range(C)])
        clauses += [[-var(v, a), -var(v, b)] for a in range(C) for b in range(a + 1, C)]
        clauses += [[-var(v, j)] for j in range(v + 1, C)]  # classes are numbered by their first point
    D2 = 4 * R2
    for u in range(N):
        for w in range(u + 1, N):
            d = dist2(points[u], points[w])
            if d > D2 or (open_ball and d == D2):
                clauses += [[-var(u, j), -var(w, j)] for j in range(C)]
    index = {p: i for i, p in enumerate(points)}
    rounds = lazy = 0
    while rounds < max_rounds:
        rounds += 1
        model = _solve(N * C, clauses, time_limit)
        if model is None:
            cover.stats = dict(rounds=rounds, lazy=lazy, result="UNSAT")
            return None
        classes = [[v for v in range(N) if var(v, j) in model] for j in range(C)]
        balls, new = [], []
        for S in classes:
            if not S:
                balls.append(None)
                continue
            pts = [points[v] for v in S]
            c, r2 = meb(pts)
            balls.append((c, r2))
            if does_not_fit(r2, R2, open_ball):
                new.append([index[p] for p in violating_subset(pts, R2, open_ball)])
        if not new:
            cover.stats = dict(rounds=rounds, lazy=lazy, result="SAT")
            return [S for S in classes if S], [b[0] for b in balls if b is not None]
        for T in new:
            clauses += [[-var(v, j) for v in T] for j in range(C)]
            lazy += 1
    raise RuntimeError("too many CEGAR rounds")


def check_cover(points, classes, centres, R2, open_ball):
    """Independent check of a cover: every point is in a class, every point of a class is inside its ball."""
    seen = set()
    for S, c in zip(classes, centres):
        for v in S:
            d = dist2(points[v], c)
            if not (d < R2 if open_ball else d <= R2):
                return False
            seen.add(v)
    return len(seen) == len(points) and len(classes) == len(centres)
