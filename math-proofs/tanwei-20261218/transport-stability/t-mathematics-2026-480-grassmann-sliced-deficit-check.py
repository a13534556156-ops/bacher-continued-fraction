#!/usr/bin/env python3
"""Replays #480; keep planar_sliced.py beside this file (or inject its four functions)."""
try:
    planar_sliced_w2_squared
except NameError:
    from planar_sliced import (planar_sliced_gap_from_plan, planar_sliced_w2_squared,
                              directional_w2_squared)

from fractions import Fraction as F
from itertools import combinations,product
from math import (cos,sin,sqrt,pi,fsum,exp,lgamma)
from random import Random


def sdiff(t):
    if abs(t)<.02:
        return t**3*(1/3-t*t/30+t**4/840-t**6/45360)
    return sin(t)-t*cos(t)


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def sub(a,b):
    return [i-j for i,j in zip(a,b)]


def angle_cost(a,b):
    return sum((i-j)**2 for i,j in zip(a,b))


def wedge(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(len(a)),2)]


def center(P):
    n=len(P)
    mu=[F(sum(c),n) for c in zip(*P)]
    return [sub(p,mu) for p in P]


def rig_test(X,Y):
    X,Y=center(X),center(Y)
    n=len(X)
    d=len(X[0])
    E=lambda v:sum(v)/n
    trA=E(dot(x,x) for x in X)
    lam=E(dot(x,y) for x,y in zip(X,Y))/trA
    U=[sub(y,[lam*r for r in x]) for x,y in zip(X,Y)]
    A=[[E(x[i]*x[j] for x in X) for j in range(d)] for i in range(d)]
    C=[[E(u[i]*u[j] for u in U) for j in range(d)] for i in range(d)]
    M=[[E(x[i]*u[j] for x,u in zip(X,U)) for j in range(d)] for i in range(d)]
    J=list(product(range(n),repeat=2))
    v=E(dot(wedge(x,u),wedge(x,u)) for x,u in zip(X,U))
    Ev=[E(w[j] for w in [wedge(x,u) for x,u in zip(X,U)]) for j in range(d*(d-1)//2)]
    pairs=sum(dot(wedge(sub(X[i],X[j]),sub(U[i],U[j])),
                  wedge(sub(X[i],X[j]),sub(U[i],U[j]))) for i,j in J)/(n*n)
    t=lambda V:sum(V[i][i] for i in range(d))
    b=t(A)*t(C)-sum(A[i][j]*C[i][j] for i in range(d) for j in range(d))
    b+=sum(u*u for rr in M for u in rr)
    assert t(M)==0 and pairs==2*(v+dot(Ev,Ev)+b)
    assert b>=0


def beta(a,b):
    return exp(lgamma(a)+lgamma(b)-lgamma(a+b))


def simpson(f,l,r,n):
    q=(r-l)/n
    return (f(l)+f(r)+fsum((4 if i%2 else 2)*f(l+i*q) for i in range(1,n)))*q/3


def normalized_kernel(d,k,phi,n=160):
    """Psi_{d,k}(phi)/sin(phi)^(k+2), for small positive phi."""
    s,c=sin(phi),cos(phi)
    a,b=k/2,(d-k)/2
    def inner(w):
        cap=w/sqrt(c*c+s*s*w*w)
        def f(r):
            v=1-(s*r)**2
            return r**k*v**(b-1)*(sqrt(v)*w-r*c)
        return simpson(f,0,cap,n)
    if d==2:
        return inner(1)/beta(a,b)
    return 2*simpson(lambda z:sin(z)**(d-3)*inner(cos(z)),0,pi/2,n)/(beta(a,b)*beta(.5,(d-2)/2))


def kernel_constant(d,k):
    E=.5 if d==2 else beta((k+3)/2,(d-2)/2)/(2*beta(.5,(d-2)/2))
    return 2*E/(beta(k/2,(d-k)/2)*(k+1)*(k+2))


def main():
    rng=Random(480)
    exact=0
    for t in range(64):
        n,d=rng.randrange(3,8),rng.randrange(2,7)
        X=[[rng.randrange(-4,6) for j in range(d)] for i in range(n)]
        Y=[[rng.randrange(-4,6) for j in range(d)] for i in range(n)]
        rig_test(X,Y)
        exact+=1
    tri=tuple((cos(2*j*pi/3)/sqrt(3),sin(2*j*pi/3)/sqrt(3)) for j in range(3))
    rotations=0
    for t in (.25,.13,.07,.03,.013,.006,.002,.0009):
        c,s=cos(t),sin(t)
        R=[(c*x-s*y,s*x+c*y) for x,y in tri]
        gap=planar_sliced_gap_from_plan(tri,R,[(j,j,1) for j in range(3)])
        want=2*sdiff(t)/pi
        assert abs(gap/want-1)<1e-7
        v=planar_sliced_w2_squared(tri,R)
        raw=fsum(angle_cost(p,r) for p,r in zip(tri,R))/3
        assert abs(2*v-(raw-want))<1e-13
        rotations+=1

    sampled=0
    for j in range(5):
        P=[(rng.uniform(-2,2),rng.uniform(-2,2)) for _ in range(4)]
        Q=[(rng.uniform(-2,2),rng.uniform(-2,2)) for _ in range(5)]
        a=[1,2,3,4]
        b=[5,2,1,4,1]
        z=planar_sliced_w2_squared(P,Q,a,b)
        n=4096
        approx=fsum(directional_w2_squared(P,Q,pi*(k+.5)/n,a,b) for k in range(n))/n
        assert abs(z-approx)<2e-6
        sampled+=1
    kernel=0
    for d,k in ((2,1),(3,1),(4,2),(5,3),(6,5),(10,3),(30,2)):
        con=kernel_constant(d,k)
        for t in (.04,.01,.002):
            calc=normalized_kernel(d,k,t)
            assert abs(calc/con-1)<5e-3
            if k==1:
                assert abs(calc*sin(t)**3/(sdiff(t)/(pi*d))-1)<2e-6
            kernel+=1
    print('exact wedge/center regression checks:',exact)
    print('analytic planar rotation, weighted quadrature, Grassmann kernel checks:',
          rotations,sampled,kernel)
    print('triangle: planar deficit=2(sin(theta)-theta*cos(theta))/pi, shape cost=sin(theta)^2/3')
    print('author replay: PASS')


if __name__=='__main__':
    main()
