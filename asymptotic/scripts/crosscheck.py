#!/usr/bin/env python3
"""Cross-check Section 4 using a separate copy of the exact parameters.
Run with python3 -B scripts/crosscheck.py from the asymptotic directory.
Printed intervals are rounded outwards.
"""
from fractions import Fraction as F


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def bracket(name, x, digits=16):
    scale = 10 ** digits
    lo = (x.numerator * scale) // x.denominator
    hi = -((-x.numerator * scale) // x.denominator)

    def fixed(integer):
        units, frac = divmod(abs(integer), scale)
        return ('-' if integer < 0 else '') + f'{units}.{frac:0{digits}d}'

    print(f'{name:30s} [{fixed(lo)}, {fixed(hi)}]')


def check():
    beta, rho, s, sigma, zeta, tangent, omega, u = map(F, (
        '0.78425', '0.85092', '0.1259', '0.72522', '0.67317', '1.34065',
        '0.012445', '0.7967'))
    target = F('1.16572')
    require(0 < s < sigma < 1 and 0 < rho < 1 and 0 < zeta <= 1, 'domain')
    require(min(beta, omega, tangent) > 0, 'signs')
    B = (1 + zeta*zeta) / 4
    A = 2*B / zeta
    a, b = sigma**2, rho**2
    x = s*s / a
    require(0 < x < 1, 'log series')
    # -a*log(1-x). Compare the stated majorant with a second,
    # independent majorant from 2*atanh(x/(2-x)).
    cp = a * (sum(x**i / i for i in range(1, 6)) + x**6 / (6*(1-x)))
    y = x / (2-x)
    require(0 < y < 1, 'atanh series')
    c_lo = 2*a * sum(y**k / k for k in (1, 3, 5, 7))
    c_hi = c_lo + 2*a*y**9 / (9*(1-y*y))
    require(0 < c_lo < c_hi < cp, 'log majorant')
    m0 = 1 + A*(1-beta*rho)**2 + B*beta**2
    for name, value in [('A', A), ('B', B), ('x0', x), ('c+', cp),
                        ('c+ - c_hi', cp-c_hi), ('M0', m0)]:
        bracket(name, value)

    # Coefficients obtained by expanding the square before grouping powers.
    def majorant(j):
        return (((1+A)*s*s/tangent + 2*j*cp) * a**(2*j-2)
                + (A*b**(2*j)-B) * beta**2 / tangent)

    def coeff(j):
        return majorant(j) - 2*A*s*beta * a**(j-1) * b**j / tangent

    d1, d2 = coeff(1), coeff(2)
    margin1, margin2 = 2*omega*(3*u-1)-d1, -4*omega-d2
    require(min(margin1, margin2) > F(1, 10**6), 'low degrees')
    # Of the three positive sequences in majorant(j), the ratios are
    # a^2, (1+1/j)*a^2 and b^2, all < 1 for j >= 3.
    max_ratio = max(a*a, F(4, 3)*a*a, b*b)
    require(4*sigma**4 < 3 and max_ratio < 1, 'tail ratios')
    tail = majorant(3)
    require(tail < F('-0.086'), 'infinite tail')
    for name, value in [('d1', d1), ('d2', d2), ('margin1', margin1),
                        ('margin2', margin2), ('4*sigma^4', 4*sigma**4),
                        ('max ratio', max_ratio), ('tail bound', tail),
                        ('-0.086 - tail bound', F('-0.086')-tail)]:
        bracket(name, value)

    q = m0/tangent - 1 + F(3, 2)*omega*u*u
    require(0 < q < 1, 'exp series')
    # Compare directly after clearing the positive denominator 6-2q.
    denom = 6 - 2*q
    numerator = tangent * (6 + 4*q + q*q)
    cutoff = target**2 - F('0.0000075')
    require(denom > 0 and numerator < cutoff*denom, 'strict printed gap')
    upper = numerator/denom
    # A separate exact comparison in log coordinates.
    # log(r) = 2*atanh(v) > 2*(v+v^3/3) for r>1 and v=(r-1)/(r+1).
    r = cutoff/tangent
    require(r > 1, 'positive log')
    v = (r-1)/(r+1)
    log_margin = 2*(v + v**3/3) - q
    require(log_margin > 0, 'independent log comparison')
    for name, value in [('q', q), ('upper square', upper),
                        ('target^2 - upper square', target**2-upper),
                        ('cutoff - upper square', cutoff-upper),
                        ('2*(v+v^3/3) - q', log_margin)]:
        bracket(name, value)
    require(upper < F('1.1657168')**2, 'additional upper bound')
    print('PASS (all comparisons exact)')


if __name__ == '__main__':
    check()
