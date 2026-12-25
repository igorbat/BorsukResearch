"""Exact geometry of finite sets of integer points: minimum enclosing ball (Welzl's algorithm with move-to-front)
in rational arithmetic, and minimal subsets that do not fit into a ball of a given radius.

A set S fits into a closed ball of squared radius R2 iff r2(S) <= R2, into an open one iff r2(S) < R2, where r2(S)
is the squared radius of the minimum enclosing ball. By Helly's theorem a set that does not fit contains a subset
of at most dim + 1 points that does not fit; `violating_subset` returns a minimal one.
"""
from fractions import Fraction


def dist2(u, v):
    return sum((a - b) * (a - b) for a, b in zip(u, v))


def _circumball(B):
    """Smallest ball with all points of B on its boundary and its centre in the affine hull of B.

    B must be affinely independent (Welzl's recursion guarantees this in exact arithmetic)."""
    p0 = B[0]
    if len(B) == 1:
        return tuple(Fraction(a) for a in p0), Fraction(0)
    Q = [[a - b for a, b in zip(p, p0)] for p in B[1:]]
    m = len(Q)
    # centre = p0 + sum_j lam_j Q_j with 2 <Q_i, centre - p0> = |Q_i|^2, i.e. G lam = diag(G) / 2 for the Gram matrix G
    A = [[Fraction(sum(a * b for a, b in zip(Q[i], Q[j]))) for j in range(m)] + [Fraction(sum(a * a for a in Q[i]), 2)]
         for i in range(m)]
    for col in range(m):
        piv = next((r for r in range(col, m) if A[r][col] != 0), None)
        if piv is None:
            raise ValueError("affinely dependent boundary set")
        A[col], A[piv] = A[piv], A[col]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col] / A[col][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    lam = [A[i][m] / A[i][i] for i in range(m)]
    c = tuple(p0[t] + sum(lam[j] * Q[j][t] for j in range(m)) for t in range(len(p0)))
    return c, sum((ci - pi) ** 2 for ci, pi in zip(c, p0))


def meb(points):
    """Minimum enclosing ball of a nonempty list of integer points: (centre, r2), both exact (Fractions)."""
    L = list(points)
    dim = len(L[0])

    def mtf(n, B):
        ball = _circumball(B) if B else None
        if len(B) == dim + 1:
            return ball
        for i in range(n):
            p = L[i]
            if ball is None or dist2(p, ball[0]) > ball[1]:
                ball = mtf(i, B + [p])
                L.insert(0, L.pop(i))  # move to front: the elements before i shift by one, so i + 1 is next
        return ball

    return mtf(len(L), [])


def does_not_fit(r2, R2, open_ball):
    return r2 >= R2 if open_ball else r2 > R2


def violating_subset(S, R2, open_ball):
    """Minimal subset of S (a list of points that does not fit) that does not fit either."""
    c, r2 = meb(S)
    assert does_not_fit(r2, R2, open_ball)
    T = [p for p in S if dist2(p, c) == r2]  # the boundary points determine the ball
    i = 0
    while i < len(T):
        U = T[:i] + T[i + 1:]
        if U and does_not_fit(meb(U)[1], R2, open_ball):
            T = U
        else:
            i += 1
    return T
