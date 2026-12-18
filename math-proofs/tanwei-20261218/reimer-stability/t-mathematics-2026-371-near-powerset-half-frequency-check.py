#!/usr/bin/env python3
"""Replay finite controls for Tanwei #371, standard library only."""
from itertools import combinations
from fractions import Fraction as Q
from collections import defaultdict
from math import log2

def union_closed(A):
    return all(x|y in A for x,y in combinations(A,2))

def all_uc(n):
    M=1<<n
    for mask in range(1,1<<M):
        A={x for x in range(M) if mask>>x&1}
        if union_closed(A):yield A

def submasks(v):
    w=v
    while True:
        yield w
        if not w: break
        w=(w-1)&v

def check(A,n,I):
    M=1<<I.bit_count()
    K=((1<<n)-1)^I
    parts=defaultdict(set)
    for x in A: parts[x&K].add(x&I)
    U=parts[0]
    h=M-len(U); a=len(A)-len(U)
    D=set(submasks(I))-U
    assert h==len(D)
    checks=0
    for i in submasks(I):
        if not i or i.bit_count()!=1: continue
        hi=sum(bool(x&i) for x in D)
        Gi={x^i for x in U if x&i}
        assert len(Gi)==M//2-hi
        for t,B in parts.items():
            Bt={x for x in B if not x&i}
            B1={x^i for x in B if x&i}
            J={x|y for x in Bt for y in Gi}
            L={x&y for x in Bt for y in Gi}
            assert J<=B1
            assert len(Bt)*len(Gi)<=len(J)*len(L)
            assert len(Bt)*len(Gi)<=len(B1)*(M//2)
            checks+=1
        full=sum(bool(x&i) for x in A)
        out=full-(M//2-hi)
        assert 2*(M-hi)*out>=a*(M-2*hi)
        assert (2*full-len(A))*(M-hi)>=(h-2*hi)*(M-hi)-a*hi
        if (h-2*hi)*(M-hi)>=a*hi:
            assert 2*full>=len(A)
    if h and h<M//4:
        d=I.bit_count()
        ell=log2(M/h)-2
        mid=(h/2)*(1-ell/d)
        assert min(sum(bool(x&(1<<j)) for x in D)
                   for j in range(n) if I>>j&1) <= mid+1e-12
        if a*d-a*ell < 2*(M-mid)*ell-1e-12:
            assert any(2*sum(bool(x&(1<<j)) for x in A)>=len(A)
                       for j in range(n) if I>>j&1)
    return checks

for n in range(1,5):
    families=cubes=fibres=0
    for A in all_uc(n):
        families+=1
        for I in range(1,1<<n):
            cubes+=1
            fibres+=check(A,n,I)
    print(n,families,cubes,fibres)

# Exact equality for every unweighted one-coordinate hole count in these cubes,
# and weighted probability equalities for a genuinely unequal product measure.
for d in range(1,10):
    m=1<<(d-1); v=m; M=m<<1
    for t in range(m+1):
        G=set(range(m-t,m))
        assert all(x|y in G for x in G for y in range(m))
        U=set(range(m))|{x|v for x in G}
        assert union_closed(U)
        assert Q(len(G),len(U))==Q(M-2*(m-t),2*(M-(m-t)))
p=(Q(1,3),Q(2,5),Q(4,7),Q(3,8))
def w(x,p):
    z=Q(1)
    for j,q in enumerate(p):z*=q if x>>j&1 else 1-q
    return z
v=1<<(len(p)-1); m=v
for t in range(m+1):
    G=set(range(m-t,m))
    U=set(range(m))|{x|v for x in G}
    rho=sum((w(x,p[:-1]) for x in G),Q(0))
    pu=sum((w(x,p) for x in U if x&v),Q(0))/sum(w(x,p) for x in U)
    assert pu==p[-1]*rho/(1-p[-1]+p[-1]*rho)
print('sharp unweighted and tilted controls: PASS')
