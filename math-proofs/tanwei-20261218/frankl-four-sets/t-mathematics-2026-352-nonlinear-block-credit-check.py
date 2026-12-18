#!/usr/bin/env python3
"""TV #352, rational nonlinear capacity and pair-core star checks."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from random import Random
from collections import Counter

def subsets_mask(D):
    W=D
    while True:
        yield W
        if not W:break
        W=(W-1)&D

def instance(k,m):
    B=[3]+[3<<(2+2*i) for i in range(k)]
    c=2+2*k
    B += [1<<c]+[1<<j for j in range(c+1,c+m+1)]
    E=[(0,i) for i in range(1,k+1)]+[(0,k+1,j) for j in range(k+2,k+m+2)]
    EE=[sum(B[i] for i in x) for x in E]
    return B,E,EE

def positive(k,m,a,b,c,y):
    a,b,c,y=map(F,(a,b,c,y))
    s=b/3; t=(a-k*s)/m; q=c/m
    assert min(s,t,q,b,y)>0
    B,E,EE=instance(k,m)
    W=[a]+[b]*k+[c]+[y]*m
    w=[v for i,v in enumerate(W) for _ in range(B[i].bit_count())]
    pay=[{0:s,j:b} for _,j in E[:k]]+[{0:t,k+1:q,j:y} for _,_,j in E[k:]]
    assert all(sum(u.get(i,0) for u in pay)==v for i,v in enumerate(W))
    def ww(U):
        return sum(w[i] for i in range(len(w)) if U>>i&1)
    # (I) for the core: static petals disjoint from one another and star.
    assert all(2*s*((1<<u)-1)<=b*u for u in range(3))
    count1=0
    for eps in (0,1):
        for ell in range(m+1):
            assert 2*t*(m*((1<<eps)-1)+(1<<eps)*ell)<=c*eps+y*ell
            count1+=1
    # (I) for c. Check every symmetry type in its used external support.
    for u in range(3):
        for ell in range(m+1):
            assert q*(m*((1<<u)-1)+(1<<u)*ell)<=a*u+y*ell
            count1+=1
    for i in [*range(1,k+1),*range(k+2,k+m+2)]:
        e,= [j for j,F0 in enumerate(E) if i in F0]
        for U in subsets_mask(EE[e]^B[i]):
            assert B[i].bit_count()*pay[e][i]*((1<<U.bit_count())-1)<=ww(U)
            count1+=1
    # (II): if K occurs in only one e, U may be restricted to that e.
    count2=0; multi=set()
    for e,H in enumerate(EE):
        for K in subsets_mask(H):
            if sum(bool(K&B[i]) for i in E[e])<2:continue
            mult=sum(K&U==K for U in EE)
            if mult>1:
                multi.add(K)
                continue
            for X in subsets_mask(H^K):
                U=K|X
                p=sum((K&B[i]).bit_count()*pay[e][i] for i in E[e])
                assert p*(1<<X.bit_count())<=ww(U)
                count2+=1
    assert multi=={B[k+1]|u for u in (1,2,3)}
    # Multiple K = one or both core points plus c, U has u core points and ell leaves.
    for j in (1,2):
        for u in range(j,3):
            for ell in range(m+1):
                assert (1<<(u-j))*(j*t+q)*(m+ell)<=a*u+c+y*ell
                count2+=1
    return B,E,EE,w,pay,(count1,count2)

def check_neg(k,m):
    h=2**m;u=F(m,7)
    alpha,beta=F(h-1,h+1),F(1,h+1)
    gamma,eta=F(h-1,3*h+1),F(1,3*h+1)
    rc=(alpha+u*beta)/(1-u*eta)
    ry=beta+eta*rc
    v=gamma*rc+u*ry
    assert v==((h-1)**2+u*(5*h-1))/((h+1)*(3*h+1-u))
    margin=1-F(k,9)-v
    assert margin>0
    eps=margin/(2*(F(k,3)+gamma+2*u*eta))
    B=F(1,3)+eps; C=rc+eps; Y=ry+2*eta*eps
    vec=[-1+k*B/3+gamma*C+u*Y,-B+F(1,3),
         -C+alpha+u*Y,-Y+beta+eta*C]
    assert max(vec)<0
    # Independent exact product-count by enumerating the part incident to each
    # single centre. Omitted coordinates are unbiased and cancel.
    BB,ES,EE=instance(k,m)
    N=2+2*k+1+m
    centers=[0,1,k+1,k+2]
    ratios=[]
    for i in centers:
        K=[q^BB[i] for q in EE if q&BB[i]]
        A=0
        for q in K:A|=q
        X=[r for r in subsets_mask(A) if all(r&q!=q for q in K)]
        rat=[F(len(X)-2*sum(r>>j&1 for r in X),len(X)) for j in range(N)]
        ratios.append(rat)
    vA,vP,vC,vY=ratios
    assert (vA[2],vA[2+2*k],vA[-1])==(F(1,3),alpha,beta)
    assert (vP[0],vC[0],vC[-1],vY[0],vY[2+2*k])==(F(1,3),gamma,eta,F(1,7),F(1,7))
    return v,margin

def closed_test(n,G,rng):
    # Build possibly empty stable union-closed tests from added free rows,
    # and remove empty row on some trials (if present).
    S={rng.randrange(1<<n) for _ in range(rng.randrange(1,9))}
    def clos(Q):
        A={0}
        for x in Q:A|={x|y for y in A}
        return A
    T=clos(G);U=clos(S)
    B={x|y for x in U for y in T}
    if rng.randrange(2):B.discard(0)
    return B

def extra_positive_controls(W,E,w):
    n=len(w);rng=Random(n)
    for _ in range(44):
        B=closed_test(n,E,rng)
        sc=sum(2*sum(w[i] for i in range(n) if r>>i&1)-sum(w) for r in B)
        assert sc>=0
        if B and 0 not in B:assert sc>=min(w)
    print('44 stable controls at dimension',n)

if __name__=='__main__':
    for k,m,Q in [(6,7,(21,7,14,8)),(7,4,(63,21,28,22))]:
        B,E,EE,w,pay,ct=positive(k,m,*Q)
        print('FC nonlinear capacity (k,m), local reduced constraints',(k,m),ct)
        extra_positive_controls(B,EE,w)
    vals=[]
    for k,m in [(6,i) for i in range(1,5)]+[(7,1)]:
        v,g=check_neg(k,m)
        vals.append((k,m,v,g))
    print('nonFC normalized branch contribution and strict gap',vals)
    # Under full symmetry the new LP itself cannot pass below these gates.
    gates=[]
    for k in (6,7):
        c0=F(2*(9-k),9)
        bound=7*(7*c0-2)/(2+c0)
        gates.append(bound)
    assert gates==[F(7),F(35,11)]
    print('lower gates on m for this capacity criterion',gates)
    # #334 fractional block-pair obstruction.
    new=F(25,147)
    assert new < F(2,9) < F(1,3)
    print('fractional block-pair max dynamic contribution / required for k=7 / k=6',
          new,F(2,9),F(1,3))
