"""A second exact check, reading the manuscript.
Cap recurrence with Machin's formula, direct polynomial root isolation,
and positive partial sums for the reciprocal residual probability.
Uses only the Python standard library. Does not import verify_spectral.py.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import re

Q = 10**24

def require(condition, label):
    if not condition:
        raise ValueError(label)

def low_sqrt(z):
    return F(isqrt(z.numerator*Q**2//z.denominator),Q)

def atan(x):
    require(0<=x<=F(1,4), 'arctangent input')
    a = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(20))
    return a,a+x**41/41

a,b = atan(F(1,5))
e,f = atan(F(1,239))
pi_lo,pi_hi = 16*a-4*f,16*b-4*e

def cap_and_density(n,x):
    # I_n = integral of sin(theta)^(n-2) from 0 to arccot(x).
    z = 1/(1+x*x)
    if n%2:
        I = 1-x*(low_sqrt(z)+F(1,Q))
        k = 3
        C = D = F(1,2)
    else:
        I = pi_lo/4+atan((1-x)/(1+x))[0]
        k = 2
        C,D = 1/pi_hi,1/pi_lo
    while k<n:
        I = ((k-1)*I-x*(low_sqrt(z**k)+F(1,Q)))/k
        C,D = C*k/(k-1),D*k/(k-1)
        k += 2
    require(I>0,'tail')
    v = low_sqrt(z**n)
    return C*I,C*v,D*(v+F(1,Q))

def test(n,P,m,q,bound):
    t = F(2*n+1,2*n)
    c = 1-t*t/2
    r = (1+(n-2)*c)/(n-1)
    require(n>=16 and F(46,100)<c<F(1,2) and c<r<F(54,100),'spectrum')
    # H^2 * (c+sqrt(r)) >= 1-c  is an inequality between rationals
    # after squaring the rearranged expression on the search interval.
    left,right = Q//2,3*Q//4
    def ok(i):
        z = F(i,Q)**2
        return 0 < 1-c-c*z and r*z*z >= (1-c-c*z)**2
    while right-left>1:
        i = (left+right)//2
        if ok(i): right=i
        else: left=i
    H = F(right,Q)
    require(ok(right) and not ok(left),'threshold')
    p = F(P,10**9)
    L = H-F(49,100*n)
    U = H+F(59,100*n)
    l,d0,d1 = cap_and_density(n,L)
    u,s0,s1 = cap_and_density(n,U)
    require(0<2*c*H/t<1 and s1<=2*c*H/t*d0,'slope ratio')
    require(l-d1*(H-L)>p and u+s0*(U-H)>p>0,'cap bound')
    # (1-2p)^(-m) >= sum_{j=0}^500 binomial(m+j-1,j) (2p)^j.
    target = F((2*n+1)**n-(2*n-1)**n,q+1)
    term = total = F(1)
    for j in range(1,501):
        term *= 2*p*(m+j-1)/j
        total += term
        if total>target: break
    require(0<2*p<1 and total>target and bound==2*m+q,'residual')
    print(n, j, bound)

src = (Path(__file__).resolve().parents[2]/'main_upper_bounds_borsuk_v2.tex').read_text(encoding='utf-8')
src = src.split(r'\label{th:finite}',1)[1].split(r'\end{tabular}',1)[0]
rows = re.findall(r'(?m)^(\d+)&(\d+)&(\d+)&(\d+)&(\d+)\\\\',src)
require([int(r[0]) for r in rows]==list(range(16,33)),'dimensions')
for row in rows:
    test(*map(int,row))
