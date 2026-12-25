"""Check the rational certificate in Section 5 of the LaTeX manuscript."""

import re
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / 'main_asymptotic_bound.tex'


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def parameters():
    tex = SOURCE.read_text(encoding='utf-8')
    section = tex.split(r'\section{A rational certificate}', 1)[1]
    table = section.split(r'\end{array}', 1)[0]
    pairs = re.findall(r'(\\[a-z]+|[sT])\s*=\s*(\d+\.\d+)', table)
    names = [r'\beta', r'\rho', 's', r'\sigma', r'\zeta', 'T', r'\omega']
    require([name for name, value in pairs] == names, 'unexpected parameter table')
    return tuple(Q(value) for name, value in pairs)


def verify():
    beta, rho, s, sigma, z, T, omega = parameters()
    require(0 < s < sigma < 1 and 0 < rho < 1 and 0 < z <= 1, 'parameter range')
    require(min(beta, T, omega) > 0, 'positive parameters')
    # Loss in (10). Check the discriminant without rounding.
    p = Q('0.00314')
    c = Q(2, 5) - Q(3, 64)
    a = Q(9, 2048)
    require(c > 0 and p > 0 and c*c > a, 'positive leading coefficient')
    require((2*p*c-a)**2 < 4*(c*c-a)*p*p, 'negative discriminant')
    require(2*(Q(3, 2)-p) == Q('2.99372'), 'energy coefficient')

    A = (1+z*z)/(2*z)
    B = (1+z*z)/4
    q = sigma**2
    x = s*s/q
    M0 = 1 + A*(1-beta*rho)**2 + B*beta**2
    kernels = {
        1: (6*q-1+(1-q)**6)/5,
        3: 3*q**4/2 - 3*q**5/5 + q**6/10,
        5: q**6,
    }
    # The majorants for L_0 and q*(x+L_0) are separate.
    L_plus = x**2/2 + x**3/(3*(1-x))
    c_plus = q*(sum(x**i/i for i in range(1, 6)) + x**6/(6*(1-x)))

    def d(j):
        t = sigma**(2*j-2)
        cost = x*q**(2*j-1) + L_plus*kernels[2*j-1]
        return (s*s*t*t + A*(s*t-beta*rho**(2*j))**2 - B*beta**2)/T + 2*j*cost

    slack = (Q('2.99372')*omega-d(1), -3*omega-d(2), -2*omega-d(3))
    for j, (value, limit) in enumerate(zip(slack, ('1.65e-9', '3.87e-9', '0.067')), 1):
        require(value > Q(limit), f'degree {2*j}')

    # For j >= 4, j*sigma**(4*j-4) decreases. Drop the negative cross term.
    require(5*sigma**4 < 4, 'tail monotonicity')
    tail = (((1+A)*s*s*sigma**12 + A*beta**2*rho**16 - B*beta**2)/T
            + 8*c_plus*sigma**12)
    require(tail < Q('-0.12'), 'uniform tail bound')

    y = M0/T-1+omega
    require(0 < y < 1, 'exponential series')
    upper = T*(sum(y**i/factorial(i) for i in range(6)) + y**6/(720*(1-y/7)))
    gap = Q('1.1651014')**2 - upper
    require(gap > Q('3.83e-9'), 'squared margin')
    require(upper < Q('1.165102')**2, 'Theorem 1')

    # Round only for display.
    print('Slacks in degrees 2, 4 and 6:', *map(float, slack))
    print('Uniform tail bound:', float(tail))
    print('Gap below 1.1651014^2:', float(gap))
    print('PASS (all comparisons exact)')


if __name__ == '__main__':
    verify()
