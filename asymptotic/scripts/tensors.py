"""Finite exact tests of the tensor identities. This is not a proof."""
from itertools import product
from random import Random

def test(n,seed):
    rng=Random(seed)
    ids=range(n)
    def symmetric(d):
        a={}
        for p in product(ids,repeat=d):
            k=tuple(sorted(p))
            a[p]=a[k] if k!=p else rng.randrange(-3,4)
        return a
    T,D=symmetric(3),symmetric(5)
    def b(i,j,k,l):
        return sum(T[i,j,p]*T[p,k,l] for p in ids)
    S={(i,j):sum(T[i,k,p]*T[j,k,p] for k,p in product(ids,repeat=2)) for i,j in product(ids,repeat=2)}
    v=sum(z*z for z in S.values())
    Q=U2=W2=mu=mw=0
    for i,j,k,l in product(ids,repeat=4):
        b1,b2,b3=b(i,j,k,l),b(i,k,j,l),b(i,l,j,k)
        Q+=b1*b2
        U=b2+b3
        W=b1+b2+b3
        M=sum(D[i,a,k,l,p]*T[a,j,p] for a,p in product(ids,repeat=2))
        U2+=U*U
        W2+=W*W
        mu+=M*U
        mw+=M*W
    if not (U2==2*(v+Q) and W2==3*v+6*Q and 3*mu==2*mw):
        raise ArithmeticError((n,seed))
    return n,seed

if __name__=='__main__':
    tests=[test(n,i) for n in range(2,7) for i in range(10)]
    print(len(tests),'integer tensor tests passed')
