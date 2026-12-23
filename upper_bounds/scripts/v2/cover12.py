"""Exhaustive integer interval check for the two exceptional families in dimension 12.
All endpoints use units 10**(-6). Boxes cover continuous intervals.
The integer root is rounded down for lower bounds, up for upper bounds.
"""
from math import isqrt

S=10**6
def ceildiv(a,b):
    return -((-a)//b)

def box(u,v,x,y,g):
    # u<=smallest<=v, x<=H<=y.  The second-smallest equals one.
    # Return lower a, upper b, lower u, upper H, upper majority excess.
    y=min(y,12*v//5)
    if x>y: return
    h=0
    for _ in range(10):
        if g*h>y: return
        V=9*S*S+v*v+2*S*y+(y-(g-1)*h)**2+(g-1)*h*h
        P=isqrt(1000*V//414)+1
        T=5*S-v+max(x,g*h)
        if P<T: return
        lo=min((S+u)//(8-g),(5*S+u+max(x,g*h)-P)//4)
        if lo<=h: break
        h=lo
    if g*h>y: return
    # V, P from the preceding step remain upper bounds if h increases.
    T=5*S-v+max(x,g*h)
    delta=isqrt(max(T*T-2*V,0))
    a=(T+delta)//2
    b=min(isqrt(V//2)+1,ceildiv(P,2) if delta==0 else ceildiv(T-delta,2))
    if b<S+h: return
    return a,b,u,y,y-g*h+(b-S if g==4 else 0)

def build(g,step):
    boxes=[]
    for i in range(0,S,step):
        for j in range(0,12*S//5,step):
            z=box(i,i+step,j,j+step,g)
            if z: boxes.append(z)
    return boxes

def cost(z,w,neg):
    a,b,u,y,e=z
    A,B,U,Y,E=w
    if neg:
        return a*A-b*B+S*(2*S+u+U-y-Y)-y*Y
    return a*A+S*(-5*S+u+U-b-B-y-Y)-(b-S)*E-(B-S)*e
if __name__=='__main__':
    D=20000
    data={g:build(g,D) for g in (2,3,4)}
    for g,B in data.items():
        print('g, surviving boxes:',g,len(B))
    for neg in (True,False):
        group=data[2]+data[3] if neg else data[3]+data[4]
        bound=min(cost(z,w,neg) for i,z in enumerate(group) for w in group[i:])
        if bound<=0:
            raise ArithmeticError((neg,bound))
        print('principal minority, boxes, pairs, minimum times S^2:',
              neg,len(group),len(group)*(len(group)+1)//2,bound)
