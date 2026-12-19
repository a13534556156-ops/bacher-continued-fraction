#!/usr/bin/env python3
"""TV #446: exact small multinomial assignment controls and Gaussian checks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb, pi, sqrt
from random import Random

def counts(P):
    d={(0,0,0):1}
    for rr in P:
        e=defaultdict(int)
        for z,w in d.items():
            for j,a in enumerate(rr):
                if a:
                    k=list(z); k[j]+=1
                    e[tuple(k)]+=w*a
        d=e
    return d

def optimal_dual(P):
    d=counts(P);den=sum(d.values())
    A={a-c for a,b,c in d};B={b-c for a,b,c in d};C={a-b for a,b,c in d}
    # Price of third label fixed to zero. Coercive piecewise-linear objective
    # has a minimizer at a line intersection (or a redundant subdivision).
    vv={(a,b) for a in A for b in B}|{(a,a-c) for a in A for c in C}|{(b+c,b) for b in B for c in C}
    z=min(3*sum(w*max(a-u,b-v,c) for (a,b,c),w in d.items())+den*(u+v) for u,v in vv)
    return Q(z,3*den)

def cap(r,s):
    g=[a*b for a,b in zip(r,s)]
    h=[(1-a)*(1-b) for a,b in zip(r,s)]
    q=[(a+b)/2 for a,b in zip(r,s)]
    lo=min(q)
    return (1+sum(min(z,Q(1,3)) for z in g)-max([Q(0)]+[z-Q(2,3) for z in h]),
            1+sum(min(z*z,Q(1,3)) for z in q)-max(Q(0),(1-lo)**2-Q(2,3)))

u=sqrt(1/3);l=1-sqrt(2/3);v=1-u-l
R2=1+u*u+l*l+v*v
rows=[(a,b,10-a-b) for a in range(11) for b in range(11-a)]
N=0;grid=Q(0)
for A,B in combinations_with_replacement(rows,2):
    a,b=cap([Q(z,10) for z in A],[Q(z,10) for z in B])
    got=optimal_dual([A,B])
    assert got<=a<=b and float(b)<=R2+1e-13
    grid=max(got,grid);N+=1
assert optimal_dual([(2,2,2)]*2)==Q(4,3)
assert optimal_dual([(0,2,4),(2,1,3)])==Q(25,18)
assert optimal_dual([(2,3,1),(1,2,3),(1,2,3)])==Q(409,216)>Q(17,9)
print("n=2 exact grid transports",N,"grid best",grid,"closed-form optimum",R2)

def uniform_plurality(n):
    num=0; mass=[0]*3
    for a in range(n+1):
        na=comb(n,a)
        for b in range(n-a+1):
            z=(a,b,n-a-b);k=max(z); w=na*comb(n-a,b)
            num+=w*k
            order=[i for i,j in enumerate(z) if j==k]
            for i in order:mass[i]+=6//len(order)*w
    assert mass==[2*3**n]*3
    return Q(num,3**n)
C3=sqrt(3)/(2*sqrt(pi))
for n in (4,8,16,32,64,128,256,512):
    a=uniform_plurality(n)
    if n<=8:assert optimal_dual([(1,1,1)]*n)==a
    gap=float(a-Q(n,3))/sqrt(n)
    print("uniform plurality",n,round(gap,8),"limit",round(C3,8))
assert abs(gap-C3)<0.002

rng=Random(446)
N=0
for _ in range(240):
    P=[rng.choice(rows) for _ in range(rng.randint(1,25))]
    n=len(P); V=[]
    d0=sum((Q(z,10)-Q(1,3))**2 for r in P for z in r)/n
    for i,j in combinations(range(3),2):
        V.append(sum(Q(r[i]+r[j],10)-Q(r[i]-r[j],10)**2 for r in P)/n)
    assert sum(V)==2-3*d0
    EG=sqrt(2/pi)/4*sum(sqrt(float(w)) for w in V)
    assert EG<=C3*sqrt(1-float(3*d0/2))+1e-13
    N+=1
print(N,"exact rational covariance trace identities; normal range bounds numerically checked")
