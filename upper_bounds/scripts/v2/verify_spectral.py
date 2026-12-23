"""Exact rational certificate for the fixed-angle polar estimate (Python 3.10+).
No floating point operations or external libraries. Run from any directory.
"""
from fractions import Fraction as Q
from math import isqrt

# The number of antipodal pairs is just a witness, not an optimality claim.
PAIRS = (2602,3449,4540,5943,7737,10025,12934,16624,21292,
         27183,34603,43930,55632,70289,88619,111507,140046)
S = 10**30

def check(valid):
    if not valid:
        raise ArithmeticError('certificate failure')

def root(x):
    return Q(isqrt(x.numerator*S*S//x.denominator), S)

def up(x):
    return Q(-((-x*S)//1), S)

def normalizer(n):
    c = Q(113,355) if n%2 == 0 else Q(1,2)
    for k in range(4+n%2, n+1, 2):
        c *= Q(k-2,k-3)
    return c

def integral(n,x):
    # Unnormalised tail integral, via a positive series rounded down.
    z = 1/(1+x*x)
    term = int(S*root(z**(n-1)))
    total = j = 0
    while term:
        total += term//(n-1+2*j)
        term = term*z.numerator*(2*j+1)//(z.denominator*(2*j+2))
        j += 1
    return Q(total,S)

def upper_power(x,m):
    # Nonnegative multiplication with upward rounding, binary powering.
    acc = Q(1)
    while m:
        if m%2:
            acc = up(acc*x)
        x = up(x*x)
        m //= 2
    return acc

def verify(n,pairs):
    d = n-1
    t = 1+Q(1,2*n)
    c = 1-t*t/2
    r = c+(1-c)/d
    check(0<c<r<1 and (d*r-1)/(d-1)==c)
    check(r>=3*(1-r)/(d-1))
    check(r*r+2*r*(1-r)/(d-1)+3*(1-r)**2/((d-1)*(d+1)) <= c)
    H = up(root((1-c)/(c+root(r)))+Q(1,S))
    check(H*H*(c+root(r)) >= 1-c)
    g = 2*c*H/t
    L = H-Q(49,100*n)
    U = H+Q(59,100*n)
    check(0<L<H<U and 0<g<1)
    check((1+L*L)**n <= g*g*(1+U*U)**n)
    dl = root(1/(1+L*L)**n)+Q(1,S)
    du = root(1/(1+U*U)**n)
    val = min(integral(n,L)-dl*(H-L), integral(n,U)+du*(U-H))
    check(val>0)
    P = int(10**9*normalizer(n)*val)
    p = Q(P,10**9)
    check(0<2*p<1)
    volume = (2*n+1)**n-(2*n-1)**n
    # Keep the full shrinking product by working in blocks. Starting with
    # the volume avoids a fixed absolute error magnified by the volume.
    block = upper_power(1-2*p,128)
    a,b = divmod(pairs,128)
    value = volume*upper_power(1-2*p,b)
    for _ in range(a):
        value = up(value*block)
    q = value//1
    return n,P,pairs,q,2*pairs+q

if __name__=='__main__':
    print('n,p_times_1e9,pairs,rest,b_upper')
    for n,m in enumerate(PAIRS,16):
        print(*verify(n,m),sep=',')
