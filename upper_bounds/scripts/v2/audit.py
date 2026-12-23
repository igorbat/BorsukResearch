"""Checks of the sign constructions in Section 3 of the second manuscript. Only the standard library.
Use rational intervals of side 1/64, a different root precision, and the
smaller quadratic root in the form W/(T+sqrt(T^2-2W)).
"""
from fractions import Fraction as F
from math import isqrt,comb
from itertools import combinations,combinations_with_replacement
from collections import defaultdict

def check(test):
    if not test: raise ArithmeticError("audit failed")

def quad(f,limit,threshold=0):
    # Polynomial of degree at most 2, after the other variables are fixed.
    lo,hi=f(0),f(limit)
    check(min(lo,hi)>threshold and 2*f(limit*F(1,2))>=lo+hi)

def constants():
    r=F(207,500)
    a=F(293,1000)
    check((1+r)**2<2 and 2*(1-a)**2<1)
    for n,j,C,res,number in [(12,5,F(12,5),0,1366),(13,4,F(33,20),2,2730),(14,3,F(1),1,5462)]:
        A=F(n,2)-1
        check(sum(comb(n,k) for k in range(res,n+1,3))==number)
        ns={k if (k-1)%3==res else n-k for k in range(n+1) if k%3!=res}
        check(ns=={12:{1,4,7,10},13:{0,3,6,9,12},14:{2,5,8,11,14}}[n])
        for R,b in [(r,a),(F(1,2),F(1,2))]:
            check(R>=b and (2*R-b)*(A-1)>1)
            def gap(u):
                H=C*u
                P=A-u+H
                return R*P**2-(1+b*P)*H-(n-3+u*u)
            quad(gap,1)
        # Lemma 3. The maximum derivative in h is negative, so use h=H/j.
        B=A-1
        check((B/j-1)*C<=1)
        if n==12:
            for u in (0,1):
                check(r*B*(A+u)>(j-1)*C*u)
        else:
            check(r*B*A>(j-1)*C)
        check(r*(1-B/j)**2<=F(1,j))
        for l in [F(0),C]:
            def gap2(u):
                H=l*u
                return r*(A+u+(1-B/j)*H)**2-(n-3+u*u+2*H+H*H/j)
            quad(gap2,1,1)
    quad(lambda x:r*(7+x)**2-12-2*x-x*x,F(12,5))
    # Dimension 14. Endpoint and monotonicity conditions for the first test.
    check(2*r*5-2-2*(1-r)>0)
    check(25*r-11>=-F(65,100) and 30*r-6>=F(642,100) and 9*r>=3)
    quad(lambda u:-F(65,100)-u*u+F(642,100)*(1+u)/7,1)
    check(5462+2*14**2+2*28==5910)
    # Dimension 13. Bounds for h, b, and a.
    quad(lambda x: -1+3*(F(1,2)+x)-(F(1,2)+x)**2,F(23,20))
    check(11+F(33,10)+F(9,20)**2+3*F(33,80)**2<r*F(61,10)**2)
    check(F(5,2)**2+11+F(33,10)+F(33,20)**2<F(11,2)**2)
    check(1366+288+24+192==1870 and 2730+338+104==3172)
    families=defaultdict(list)
    for T in combinations(range(11),3):
        families[min(T[0],6)].append(set(T))
    check(len(families)==7)
    for family in families.values():
        check(all(s&t for s,t in combinations(family,2)))
    print('Scalar tests, counts, intersecting triples: OK')

S=10**8
def floor(x):return int(x*S//1)
def ceil(x):return -floor(-x)
def sqrt_lo(x):return F(isqrt(int(x*(S*S)//1)),S)
def sqrt_hi(x):return sqrt_lo(x)+F(1,S)

def enclosure(u,v,X,Y,g):
    h=F(0)
    base=9+v*v+2*Y
    for j in range(7):
        X=max(X,g*h)
        if X>Y:return
        W=base+Y**2-(g-1)*h*(2*Y-g*h)
        upper=sqrt_hi(W*F(500,207))
        T=5-v+X
        if upper<T:return
        # Either deficit or sum test must fail.
        if j<6:
            h=max(h,min((1+u)/(8-g),(5+u+X-upper)/4))
    m=sqrt_lo(max(T*T-2*W,0))
    A=(T+m)/2
    B=min(sqrt_hi(W/2),W/(T+m))
    if B<1+h:return
    E=Y-g*h+(B-1 if g==4 else 0)
    return floor(A),ceil(B),floor(u),ceil(Y),ceil(E)

def verify():
    boxes=defaultdict(list)
    for i in range(64):
        u,v=F(i,64),F(i+1,64)
        for j in range(154):
            X,Y=F(j,64),F(j+1,64)
            if X>F(12,5)*v:break
            for g in (2,3,4):
                row=enclosure(u,v,X,Y,g)
                if row:boxes[g].append(row)
    for neg in (True,False):
        group=boxes[3]+boxes[2 if neg else 4]
        check(len(group)>0)
        minimum=100*S*S
        for (a,b,u,y,e),(A,B,U,Y,E) in combinations_with_replacement(group,2):
            prod=a*A+(u+U)*S
            if neg:
                loss=(y+S)*(Y+S)+b*B-3*S*S
            else:
                loss=S*(5*S+b+B+y+Y)+e*(B-S)+E*(b-S)
            minimum=min(minimum,prod-loss)
        check(minimum>0)
        print('Minority' if neg else 'Majority',len(group),'boxes, lower bound',F(minimum,S*S))
if __name__=='__main__':
    constants()
    verify()
