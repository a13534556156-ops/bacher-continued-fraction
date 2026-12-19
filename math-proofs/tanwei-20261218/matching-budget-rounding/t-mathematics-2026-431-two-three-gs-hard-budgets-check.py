#!/usr/bin/env python3
"""Tanwei #431 independent exact finite replay; standard library only."""
from itertools import product, combinations
from fractions import Fraction as F
from collections import Counter
from math import comb
from random import Random

def masks(n):
    return range(1<<n)
def members(t):
    while t:
        b=t&-t
        yield b.bit_length()-1
        t^=b
def rankvalues(n,groups,caps,weights,full):
    out=[]
    for z in masks(n):
        uq=[sorted((weights[i] for i in members(z&g)),reverse=True) for g in groups]
        out.append(sum(sum(q[:k]) for q,k in zip(uq,caps))
                   if full or all(len(q)<=k for q,k in zip(uq,caps)) else None)
    return out
def ash(z,w):
    return sum(w[i] for i in members(z))
def dummy_mats(n,Ds):
    ans=[]
    for s in Ds:
        for T in combinations(range(n,2*n),n-s.bit_count()):
            ans.append(s|sum(1<<i for i in T))
    return set(ans)
def check_base_exchange(B):
    for x,y in product(B,repeat=2):
        for e in members(x&~y):
            assert any((x^(1<<e)^(1<<f)) in B for f in members(y&~x))
def setstat(cases,v0,v1,p0,p1,active,X,n,B0,B1,rank,rows,b):
    p=[a+b for a,b in zip(p0,p1)]
    A=active & ((1<<n)-1)
    h0=max([0]+[v0[1<<e]-p0[e] for e in members(A)])
    h1=max([0]+[v1[1<<e]-p1[e] for e in members(A)])
    HH=h0+h1
    beta0=max(v0[z]-ash(z,p0) for z in masks(n) if v0[z] is not None)
    beta1=max(v1[z]-ash(z,p1) for z in masks(n) if v1[z] is not None)
    L=beta0+beta1+sum(b)
    assert max(p,default=0)>=0
    assert all(p[i]>=0 for i in members(A))
    bc={U:sum(ash(U&((1<<n)-1),v) for v in rows) for U in (B0&B1)}
    for j in [0,1]:
        assert F(sum(ash(U&((1<<n)-1),rows[j]) for U in X),len(X))==b[j]
    assert sum(F(v0[z&((1<<n)-1)]+v1[z&((1<<n)-1)],len(X)) for z in X)==L
    can=[z for z in masks(n) if v0[z] is not None and v1[z] is not None and
         all(ash(z,row)<=x for row,x in zip(rows,b))]
    assert max(v0[z]+v1[z] for z in can)<=L
    cases['priced_expected_LPs']+=1
    for U in masks(2*n):
        if U&~active:continue
        part=U|rank
        if not any(part&T==part for T in B0) or not any(part&T==part for T in B1):continue
        z=part&((1<<n)-1)
        deficit=n-part.bit_count()
        assert v0[z]>=beta0+ash(z,p0)-h0*deficit
        assert v1[z]>=beta1+ash(z,p1)-h1*deficit
        assert v0[z]+v1[z]>=beta0+beta1+ash(z,p)-HH*deficit
        cases['priced_common_partials']+=1

def priced_cases():
    r=Random(431); stats=Counter()
    for it in range(450):
        n=r.randrange(3,6); full=it%2
        G=[]; capacities=[]; valuations=[];price=[]
        for j in range(2):
            m=r.randrange(2,4); gs=[0]*m
            for u in range(n):gs[r.randrange(m)]|=1<<u
            cs=[min(r.randrange(1,3),a.bit_count()) for a in gs]
            w=[r.randrange(2,6) for _ in range(n)]
            f=rankvalues(n,gs,cs,w,full)
            # Constant adjusted profit within each block, with ties on positive rank.
            margins=[r.randrange(0,3) if full else r.randrange(1,5) for _ in gs]
            pi=[w[i]-next(margins[j] for j,a in enumerate(gs) if a>>i&1) for i in range(n)]
            G.append(gs);capacities.append(cs);valuations.append(f);price.append(pi)
        if any(a+b<0 for a,b in zip(*price)):continue
        Ds=[]
        for v,p in zip(valuations,price):
            best=max(v[z]-ash(z,p) for z in masks(n) if v[z] is not None)
            Ds.append([z for z in masks(n) if v[z] is not None and v[z]-ash(z,p)==best])
        BB=[dummy_mats(n,D) for D in Ds]
        if len(BB[0]&BB[1])<2:continue
        if it<160:
            check_base_exchange(BB[0]);check_base_exchange(BB[1])
            stats['lift_rank_checks']+=2
        common=sorted(BB[0]&BB[1]); r.shuffle(common)
        X=common[:min(len(common),r.randrange(2,5))]
        fixed,union=(1<<(2*n))-1,0
        for z in X:fixed&=z;union|=z
        active=union&~fixed
        if full:
            assert all(price[j][e]>=0 for j in (0,1) for e in members(active&((1<<n)-1)))
        elif any(price[j][e]<0 for j in (0,1) for e in members(active&((1<<n)-1))):
            stats['negative_active_split_cases']+=1
        pp=[p+q for p,q in zip(*price)]
        q=[r.randrange(2) for j in range(n)]
        rows=[[a*c for a,c in zip(pp,q)],[a*(1-c) for a,c in zip(pp,q)]]
        b=[sum(F(ash(z&((1<<n)-1),a),len(X)) for z in X) for a in rows]
        setstat(stats,*valuations,*price,active,X,n,*BB,fixed,rows,b)
    return stats

def triopt(perms):
    n=len(perms[0]); B=n//2
    p=[]
    for j in range(n):
        p.append(tuple(perm.index(j) for perm in perms))
    best=-1;witness=None;expand=n
    for X in masks(n):
        s=X.bit_count()
        cap=n+B-2*s
        if cap<0:continue
        penalty=[sum(X>>u&1 for u in pp) for pp in p]
        value=12*s+3*sum(sorted((3-z for z in penalty),reverse=True)[:cap])
        if value>best:
            best=value
            witness=(X,s,min(cap,n))
        if 9*n<=20*s<=11*n:
            expand=min(expand,sum(d>0 for d in penalty)-s)
    L=9*n+3*B
    assert best<=L
    return L,best,expand,witness

def finite3():
    r=Random(4313)
    n=12
    pick=None
    for _ in range(36):
        z=[tuple(range(n))]
        for _ in range(2):
            p=list(range(n));r.shuffle(p);z.append(tuple(p))
        v=triopt(z)
        if pick is None or (v[0]-v[1],v[2])>(pick[1][0]-pick[1][1],pick[1][2]):
            pick=z,v
    assert pick[1][0]>pick[1][1]
    return pick
if __name__=='__main__':
    print("two valued demands / common-partial certificates:",dict(sorted(priced_cases().items())))
    print("three full-domain weighted ranks / L*4, V*4, finite band expansion, witness:",finite3())
