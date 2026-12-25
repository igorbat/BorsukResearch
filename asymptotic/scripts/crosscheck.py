"""Rational cross-check using the kernel ODE and logarithms, independent of the parameter parser."""

from fractions import Fraction as Q
from math import comb


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def kernel(ell, q):
    # (1-q) H' + 6 H = 6 q**ell, with H(0)=0.  The recurrence stops at 6.
    a = Q(0)
    out = Q(0)
    for k in range(6):
        a = (6 * (ell == k) - (6 - k) * a) / (k + 1)
        out += a * q**(k + 1)
    integral = 6 * sum((-1)**k * comb(ell, k) *
                       ((1-q)**k - (1-q)**6) / (6-k) for k in range(ell+1))
    check(out == integral, 'kernel')
    return out


def log_interval(u):
    # 2 atanh(v) with a geometric upper bound on the omitted terms.
    v = (u-1)/(u+1)
    check(0 < v < 1, 'log argument')
    n = 6
    lo = 2 * sum(v**(2*k+1)/(2*k+1) for k in range(n))
    hi = lo + 2*v**(2*n+1)/((2*n+1)*(1-v*v))
    return lo, hi


def main():
    beta, rho, s, sigma, zeta, T, omega = map(Q, (
        '0.780724607', '0.857485848', '0.128137910', '0.706826074',
        '0.669113290', '1.339442051', '0.013841222'))
    check(beta > 0 and 0 < rho < 1 and 0 < s < sigma < 1 and
          0 < zeta <= 1 and T > 0 and omega > 0, 'ranges')

    # For u>=0, (p+c*u)**2 - a*u*(1+u) is bounded below by
    # its minimum on the whole real line.
    p, c, a = Q('0.00314'), Q(113, 320), Q(9, 2048)
    check(c*c > a and p*p - (a-2*c*p)**2/(4*(c*c-a)) > 0, 'loss')
    A, B = (zeta + 1/zeta)/2, (zeta**2 + 1)/4
    q = sigma**2
    x = (s/sigma)**2
    L = (3-x)*x*x/(6*(1-x))
    # Divide the inequalities by 2j and expand the three powers separately.
    v = (1+A)*s*s
    w = A*beta*beta
    k = B*beta*beta
    for j, coeff in enumerate([Q(3, 2)-p, -Q(3, 4), -Q(1, 3)], 1):
        ell = 2*j-1
        jac = x*q**ell + L*kernel(ell, q)
        geom = (v*q**(2*j-2) + w*rho**(4*j)
                - 2*A*s*beta*q**(j-1)*rho**(2*j) - k)
        diff = (2*j)*(omega*coeff - jac) - geom/T
        check(diff > 0, f'degree {2*j}')
        print(f'degree {2*j} slack {float(diff):.13g}')

    # Compare the manuscript tail to a coarser envelope. The bound L
    # replaces every denominator from degree three onwards by 3, so
    # q*(x+L) dominates c_plus.
    check(kernel(5, q) == q**6, 'H5')
    check(max(q*q, rho**4, Q(5,4)*q*q) < 1, 'tail ratios')
    tail = (v*q**6 + w*rho**16 - k)/T + 8*q**7*(x + L)
    check(tail < Q('-0.12'), 'tail')
    y = (1+A-2*A*beta*rho+w*rho**2+k)/T + omega - 1
    check(0 < y < 1, 'exponent')
    low, high = Q('1.1651013983561'), Q('1.1651013983563')
    check(log_interval(low**2/T)[1] < y < log_interval(high**2/T)[0], 'base')
    check(log_interval((Q('1.1651014')**2-Q('3.83e-9'))/T)[0] > y,
          'squared margin')
    print('1.1651013983561 < sqrt(T exp(y)) < 1.1651013983563')
    print('PASS (rational comparisons)')


if __name__ == '__main__':
    main()
