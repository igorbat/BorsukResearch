"""Check the rational certificate in Section 4 of the LaTeX manuscript."""

import re
from fractions import Fraction as Q
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / 'main_asymptotic_bound.tex'


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def parameters():
    tex = SOURCE.read_text(encoding='utf-8')
    section = tex.split(r'\section{A rational certificate}', 1)[1]
    table = section.split(r'\end{array}', 1)[0]
    pairs = re.findall(r'(\\[a-z]+|[sTu])\s*=\s*(\d+\.\d+)', table)
    names = [r'\beta', r'\rho', 's', r'\sigma', r'\zeta', 'T', r'\omega', 'u']
    require([name for name, value in pairs] == names, 'unexpected parameter table')
    return tuple(Q(value) for name, value in pairs)


def verify():
    beta, rho, s, sigma, z, T, omega, u = parameters()
    require(0 < s < sigma < 1 and 0 < rho < 1 and 0 < z <= 1, 'parameter range')
    require(min(beta, T, omega) > 0, 'positive parameters')
    A = (1 + z*z) / (2*z)
    B = (1 + z*z) / 4
    M0 = 1 + A*(1 - beta*rho)**2 + B*beta**2
    x = (s/sigma)**2
    c_plus = sigma**2 * (sum(x**i/i for i in range(1, 6)) + x**6/(6*(1-x)))

    def d(j):
        a = sigma**(2*j-2)
        return ((s*s*a*a + A*(s*a - beta*rho**(2*j))**2 - B*beta**2) / T
                + 2*j*c_plus*a*a)

    gap1 = 2*omega*(3*u-1) - d(1)
    gap2 = -4*omega - d(2)
    require(min(gap1, gap2) > Q(1, 10**6), 'degrees two and four')

    # Drop the negative cross term. The remaining envelope decreases for j >= 3.
    require(4*sigma**4 < 3, 'tail monotonicity')
    tail = (((1+A)*s*s*sigma**8 + A*beta**2*rho**12 - B*beta**2) / T
            + 6*c_plus*sigma**8)
    require(tail < Q('-0.086'), 'uniform tail bound')

    q = M0/T - 1 + Q(3, 2)*omega*u*u
    require(0 < q < 1, 'exponential series')
    # From the quadratic term on, the successive ratios are at most q/3.
    upper = T * (1 + q + q**2/(2*(1-q/3)))
    gap = Q('1.16572')**2 - upper
    require(gap > Q('0.0000075'), 'squared bound')

    # All comparisons above are exact. Round only for display.
    print('Slacks in degrees 2 and 4:', float(gap1), float(gap2))
    print('Uniform tail bound:', float(tail))
    print('Gap below 1.16572^2:', float(gap))
    print('PASS (all comparisons exact)')


if __name__ == '__main__':
    verify()
