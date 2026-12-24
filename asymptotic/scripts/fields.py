#!/usr/bin/env python3
"""Exact 2D tests for Lemma 1. Run with python3 -B scripts/fields.py.
Each scalar field is a finite rational sum of x^i y^j exp(-d*(x^2+y^2)/2).
All expectations are evaluated in the ordinary monomial basis.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations
from math import factorial, prod
from random import Random

I = range(2)
pairs = tuple(product(I, repeat=2))


def check(b, msg):
    if not b:
        raise ArithmeticError(msg)


class Poly(dict):
    def addterm(self, key, a):
        new = self.get(key, 0) + a
        if new:
            self[key] = new
        else:
            self.pop(key, None)

    def __add__(self, other):
        out = Poly(self)
        if isinstance(other, Poly):
            for key, a in other.items():
                out.addterm(key, a)
        else:
            out.addterm((0, 0, 0), other)
        return out

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly({k: a*other for k, a in self.items() if a*other})
        out = Poly()
        for (i, j, d), a in self.items():
            for (k, l, e), b in other.items():
                out.addterm((i+k, j+l, d+e), a*b)
        return out

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + other*(-1)

    def diff(self, axis):
        out = Poly()
        for key, a in self.items():
            i, j, d = key
            di, dj = (1, 0) if axis == 0 else (0, 1)
            out.addterm((i-di, j-dj, d), a*key[axis])
            out.addterm((i+di, j+dj, d), -a*d)
        return out

    def mean(self):
        return sum((a*moment(*key) for key, a in self.items()), Q(0))


@lru_cache(None)
def moment(i, j, d):
    if i % 2 or j % 2:
        return Q(0)
    # The density becomes 1/(1+d) times a normalized 2D Gaussian.
    return Q(prod(range(1, i, 2))*prod(range(1, j, 2)), (1+d)**(1+(i+j)//2))


one = Poly({(0, 0, 0): 1})
x, y, g = [Poly({key: 1}) for key in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
coords = x, y


@lru_cache(None)
def hermite(axis, k):
    if not k:
        return one
    u = hermite(axis, k-1)
    return coords[axis]*u - u.diff(axis)


def project(p, degree):
    out = Poly()
    for i in range(degree+1):
        j = degree-i
        h = hermite(0, i)*hermite(1, j)
        out += h*((h*p).mean()/(factorial(i)*factorial(j)))
    return out


def matrix(fn):
    return {(i, j): fn(i, j) for i, j in pairs}


def mul(a, b):
    return matrix(lambda i, j: sum(a[i, k]*b[k, j] for k in I))


def add(a, b, scale=1):
    return matrix(lambda i, j: a[i, j]+b[i, j]*scale)


def inner(a, b):
    return sum((a[key]*b[key]).mean() for key in pairs)


def norm(a):
    return inner(a, a)


def comp(a, k):
    return matrix(lambda i, j: project(a[i, j], k))


def tensor(a, order):
    out = {}
    for idx in product(I, repeat=order+2):
        i, j, *tail = idx
        h = hermite(0, tail.count(0))*hermite(1, tail.count(1))
        out[idx] = (a[i, j]*h).mean()/factorial(order)
    return out


def symmetric(t):
    return all(t[key] == t[tuple(sorted(key))] for key in t)


def contraction(raw):
    # x^i y^j exp(-|z|^2/2) <= (i+j)! in absolute value:
    # maximize r^k exp(-r^2/2) and use k! >= (k/e)^k.
    # Only constant terms are allowed without exponential damping here.
    bound = Q(0)
    for p in raw.values():
        for (i, j, d), a in p.items():
            check(d >= 1 or i+j == 0, 'unbounded term')
            bound += abs(a)*factorial(i+j)
    return matrix(lambda i, j: raw[i, j]*Q(1, max(1, bound)))


def hessian(f):
    return matrix(lambda i, j: f.diff(i).diff(j))


def test(raw):
    J = contraction(raw)
    check(J[0, 1] == J[1, 0], 'matrix symmetry')
    T, D = tensor(J, 1), tensor(J, 3)
    check(symmetric(T) and symmetric(D), 'full symmetry of T and D')
    L, J3 = comp(J, 1), comp(J, 3)
    A = [matrix(lambda i, j: T[i, j, k]) for k in I]
    noncommuting = mul(A[0], A[1]) != mul(A[1], A[0])
    L2 = mul(L, L)
    S = comp(L2, 0)
    U = add(L2, S, -1)
    # Polarization: the quartic polynomial z^T L(z)^2 z determines the
    # fully symmetrized coefficient. Differentiate twice and remove its mean.
    quartic = sum(coords[i]*coords[j]*L2[i, j] for i, j in pairs)
    W = comp(matrix(lambda i, j: quartic.diff(i).diff(j)*Q(1, 12)), 2)
    t, v, w = norm(L2), norm(S), norm(W)
    tr = sum(S[i, i].mean() for i in I)
    check(tr == norm(L), 'trace S')
    check(norm(U) == t-v and 3*w == 4*t-6*v, '(2)')
    JL = mul(J, L)
    C = add(JL, L2, -1)
    check(all(p.mean() == 0 for p in C.values()), 'mean C')
    C2 = tensor(C, 2)
    for (i, j, k, l), val in C2.items():
        check(val == 3*sum(D[i, a, k, l, p]*T[a, j, p] for a, p in pairs),
              'quadratic coefficient and factorial')
        for a, b, c in permutations((i, k, l)):
            check(val == C2[a, j, b, c], 'three-position symmetry')
    Z = comp(mul(W, L), 3)
    cross = inner(C, W)
    check(inner(C, L2) == inner(C, U) == cross == inner(J3, Z), '(3), Z')
    residuals = (tr-norm(JL), norm(add(C, W, Q(3, 4))),
                 norm(add(J3, Z, Q(1, 4))), (3*w-norm(Z))/16)
    gap = tr + norm(J3) - Q(3, 2)*v
    check(min(residuals) >= 0 and sum(residuals) == gap, 'sum of squares')
    return (noncommuting, cross != 0, C[0, 1] != C[1, 0],
            Z[0, 1] != Z[1, 0], gap == 0)


def main():
    # H5 for the variance-1/2 law. Multiplying by g makes this term
    # invisible to projections of orders 1 and 3 under standard Gaussian.
    h5 = g*(x*x*x*x*x - 5*x*x*x + Q(15, 4)*x)
    perturb = matrix(lambda i, j: h5 if i == j == 1 else Poly())
    check(not symmetric(tensor(perturb, 5)), 'non-Hessian perturbation')
    rank_one = g*x*(Q(1, 2)*one + y*y)
    fields = [matrix(lambda i, j: Poly()), matrix(lambda i, j: one*(i == j)),
              perturb, matrix(lambda i, j: rank_one if i == j == 0 else Poly())]
    check(sum(a != 0 for a in tensor(fields[-1], 1).values()) == 1, 'rank 1')
    rng = Random(116572)
    monomials = [x, y, x*x, x*y, y*y, x*x*x, x*x*y, x*y*y, y*y*y]
    for _ in range(12):
        f = g*sum(m*rng.randint(-3, 3) for m in monomials)
        fields.extend([hessian(f), add(hessian(f), perturb)])
    results = list(map(test, fields))
    print(len(results), 'exact rational fields passed')
    for name, column in zip(('noncommuting slices', 'nonzero cross',
                             'nonsymmetric C', 'nonsymmetric Z', 'zero gap'),
                            zip(*results)):
        print(name, sum(column))
        check(any(column), name)


if __name__ == '__main__':
    main()
