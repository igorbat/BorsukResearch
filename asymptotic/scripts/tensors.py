"""Exact column tests for Lemma 1 in an eigenbasis of S.

The symmetric arrays are algebraic examples. No field with the specified
coefficients is assumed to exist.
"""
from fractions import Fraction as F
from itertools import product
from random import Random


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def trial(n, rank, seed):
    rng = Random(seed)
    ids = range(n)
    pairs = list(product(ids, repeat=2))

    def symmetric(order):
        cache = {}

        def entry(idx):
            key = tuple(sorted(idx))
            if key not in cache:
                cache[key] = rng.randint(-4, 4)
            return cache[key]

        return {idx: entry(idx) for idx in product(ids, repeat=order)}

    # Triples summing to zero modulo rank give orthogonal slices.
    # D can have nonzero entries on all n indices, including the kernel.
    T = {idx: v if max(idx) < rank and sum(idx) % rank == 0 else 0
         for idx, v in symmetric(3).items()}
    D = symmetric(5)
    for i in range(rank):
        if not any(T[i, a, b] for a, b in pairs):
            idx = tuple(sorted((i, 0, (-i) % rank)))
            for p in T:
                if tuple(sorted(p)) == idx:
                    T[p] = 1
    S = [sum(T[j, a, b]**2 for a, b in pairs) for j in ids]
    check(sum(x > 0 for x in S) == rank, 'rank')
    check(all(sum(T[i, a, b]*T[j, a, b] for a, b in pairs) == 0
              for i, j in pairs if i != j), 'orthogonality')

    def B(i, j, k, l):
        return sum(T[i, j, p]*T[k, l, p] for p in ids)

    norm3 = 6*sum(x*x for x in D.values())
    total = mixed = 0
    for j in range(rank):
        s = S[j]
        w2 = u2 = c2 = cu = cw = 0
        for i, k, l in product(ids, repeat=3):
            b1, b2, b3 = B(i, j, k, l), B(i, k, j, l), B(i, l, j, k)
            u, w = F(b2+b3, 2), F(b1+b2+b3, 3)
            h = 3*sum(T[a, j, p]*D[i, a, k, l, p] for a, p in pairs)
            u2 += 2*u*u
            w2 += 2*w*w
            c2 += 2*h*h
            cu += 2*h*u
            cw += 2*h*w
        bj = sum(S[p]*T[i, j, p]**2 for i, p in pairs)
        check(u2 == F(bj, 2)+3*w2/4, 'three pairings (3)')
        check(cu == cw, 'column cancellation')
        square = w2 + F(8, 3)*cw + F(16, 9)*c2
        check(u2+2*cu+c2 == F(bj, 2)-F(c2, 3)+3*square/4, 'square (5)')
        total += F(c2, s)
        mixed += F(bj, s)
    check(total <= 3*norm3, 'Bessel bound')
    gap = sum(F((S[j]-S[p])**2*T[i, j, p]**2, 2*S[j]*S[p])
              for j, p, i in product(range(rank), range(rank), ids))
    check(mixed-sum(S) == gap, 'reciprocal weights (6)')
    return len(set(S[:rank])) > 1


if __name__ == '__main__':
    tests = [trial(n, k, i) for n in range(2, 7)
             for k in range(1, n+1) for i in range(5)]
    print(len(tests), 'tensor tests passed, including', sum(tests),
          'with unequal positive eigenvalues.')
