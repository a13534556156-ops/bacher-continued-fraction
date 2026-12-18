#!/usr/bin/env python3
"""#389 exact standard-library replay: OR cut, prefix optimization, conditional layer cake."""
from functools import cmp_to_key
from fractions import Fraction as F
from math import prod, lcm
from random import Random
from itertools import combinations

def masks(n):
    return range(1<<n)

def Wvals(a):
    return [prod(a[i] for i in range(len(a)) if X>>i&1) for X in masks(len(a))]

def Lvals(a,c):
    return [prod(a[i] for i in range(len(a)) if X>>i&1)
            *sum(c[i]/a[i] if X>>i&1 else -c[i] for i in range(len(a)))
            for X in masks(len(a))]

def hashsub(N):
    return [sum(1<<Y for Y in range(N) if Y!=X and Y&X==Y) for X in range(N)]

def downs_contain_zero(n):
    N=1<<n
    lows=hashsub(N)
    def go(D,b):
        yield D
        for X in range(b,N):
            if D&lows[X]==lows[X]:
                yield from go(D|(1<<X),X+1)
    return go(1,1)

def score(a,c,R):
    w,ell=Wvals(a),Lvals(a,c)
    return sum(w[X] for X in R),sum(ell[X] for X in R)

def ORs(n):
    return [(T,[X for X in masks(n) if X&T]) for T in range(1,1<<n)]

def or_ratio(a,c,T):
    return sum(c[i] for i in range(len(a)) if T>>i&1)/(prod(1+a[i] for i in range(len(a)) if T>>i&1)-1)

def prefix(a,c):
    n=len(a)
    def comp(i,j):
        l=lcm(c[i].denominator,c[j].denominator)
        x=(1+a[i])**int(c[j]*l)
        y=(1+a[j])**int(c[i]*l)
        return -(x>y)+(x<y)
    order=sorted(range(n),key=cmp_to_key(comp))
    P=[]; T=0
    for i in order:
        T|=1<<i
        P.append((or_ratio(a,c,T),T))
    return min(P)

r=Random(389)
family_tests=penalized_tests=prefix_tests=cut_edge_checks=0
for n in range(1,6):
    DS=list(downs_contain_zero(n))
    assert len(DS)==[2,5,19,167,7580][n-1]
    OR=ORs(n)
    or_families=[R for _,R in OR]
    for tr in range(3 if n==5 else 10):
        a=[F(r.randrange(1,14),r.randrange(1,11)) for _ in range(n)]
        c=[F(r.randrange(1,9),r.randrange(1,7)) for _ in range(n)]
        w,ell=Wvals(a),Lvals(a,c)
        h,Tstar=prefix(a,c)
        assert h==min(or_ratio(a,c,T) for T,R in OR)
        prefix_tests+=1
        Iscores=[(sum(w[X] for X in R),sum(ell[X] for X in R)) for T,R in OR]
        assert any(E==h*W for W,E in Iscores)
        ls=[F(-2,3),h*F(3,4),h,h*F(4,3),F(2)]
        minima=[min([F(0)]+[L-lam*W for W,L in Iscores]) for lam in ls]
        for S in DS:
            R=[X for X in masks(n) if not (S>>X&1)]
            W,L=sum(w[X] for X in R),sum(ell[X] for X in R)
            assert L>=h*W
            or_gate = not R or sorted(R) in or_families
            for lam,m0 in zip(ls,minima):
                J=L-lam*W
                assert J>=m0
                if J==m0: assert or_gate
                penalized_tests+=1
            family_tests+=1
            if r.randrange(7)==0:
                cut=sum(c[i]*w[X] for X in masks(n) if X not in R
                        for i in range(n) if not(X>>i&1) and X|(1<<i) in R)
                assert cut==L
                cut_edge_checks+=1
# Example where full OR is not optimal; hand-computable un-signed limits.
a=[F(1),F(1,100)]
c=[1+x for x in a]
assert prefix(a,c)==(F(2),1)
assert or_ratio(a,c,3)==F(301,102)
assert score([F(1),F(1)],[F(1),F(3)],[1])==(1,-2)

# Sharp full-face condition with a truly asymmetric tail.
taila=[F(7,9),F(1,2),F(2,5),F(1,8)]
tailc=[F(2),F(3),F(1),F(7)]
H,T=prefix(taila,tailc)
a=[F(1,2)]+taila
C=[X for X in masks(len(a)) if X&1 or not ((X>>1)&T)]
assert score(a,[H]+tailc,C)[1]==0
assert score(a,[H+F(1,10)]+tailc,C)[1]>0
assert score(a,[H-F(1,10)]+tailc,C)[1]<0

# A nonrectangular nested slice system, S rank 3, T rank 4.
# Different outside bits impose different intersection-closed core constraints.
allowed=[{1,3,5,7},{0,2,3,6,7},{0,4,7},{0,1,2,3,4}]
def sl(Y):
    R=set(range(8))
    for i,A in enumerate(allowed):
        if Y>>i&1: R&=A
    return R
as0=[F(3,4),F(2,3),F(1,2)]
at=[F(1,10),F(1,8),F(1,7),F(1,9)]
a=as0+at
c=[1+x for x in a]
for J in masks(len(a)):
    if J: assert prod(c[i] for i in range(len(a)) if J>>i&1)<=sum(c[i] for i in range(len(a)) if J>>i&1)
assert all(X&Y in A for A in allowed for X in A for Y in A)
assert len({tuple(sorted(sl(Y))) for Y in masks(4)})>=4
C=[J|(Y<<3) for Y in masks(4) for J in sorted(sl(Y))]
Fset=set(C)
assert 0 in Fset and all(X&Y in Fset for X in C for Y in C)
ns,nt=3,4
ws=Wvals(as0);wt=Wvals(at);ls=Lvals(as0,c[:ns]);lt=Lvals(at,c[ns:])
h,_=prefix(at,c[ns:])
assert h>=max(c[:ns])
M=[sum(ws[X] for X in masks(ns) if X not in sl(Y)) for Y in masks(nt)]
assert M[0]==0 and all(M[Z]<=M[Y] for Y in masks(nt) for Z in masks(nt) if Z&Y==Z)
H=F(0); past=F(0)
for z in sorted(set(M)-{F(0)}):
    R=[Y for Y in masks(nt) if M[Y]>=z]
    W,L=score(at,c[ns:],R)
    assert L>=h*W
    H+=(z-past)*L
    past=z
assert H==sum(M[Y]*lt[Y] for Y in masks(nt))
assert H>=h*sum(M[Y]*wt[Y] for Y in masks(nt))
fiber=[sum(ls[X] for X in sl(Y)) for Y in masks(nt)]
assert all(f <= h*m for f,m in zip(fiber,M))
full_L=score(a,c,C)[1]
assert full_L==sum(wt[Y]*fiber[Y] for Y in masks(nt))-H and full_L<0
print("exact weighted increasing families:",family_tests)
print("exact penalized comparisons / edge ledger replays / prefix vs subset:",penalized_tests,cut_edge_checks,prefix_tests)
print("nonrectangular nested slices:",len(C),"complement rows,",
      len({tuple(sorted(sl(Y))) for Y in masks(4)}),"distinct slices, L=",full_L)
