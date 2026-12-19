#!/usr/bin/env python3
"""TV #441. Exact fiber/cut enumeration plus high-precision water filling, stdlib."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from random import Random
getcontext().prec=62
eps=D("1e-52")
def dec(x): return D(x.numerator)/D(x.denominator) if isinstance(x,Q) else D(x)
@lru_cache(None)
def water(w,a):
    if a==0: return D(0),(D(0),)*len(w)
    if a==1: return D(0),(D(1),)*len(w)
    ww=sorted(map(dec,w)); T=dec(a)
    if len(w)==1:return ww[0]*(1-T),(T,)
    K=D(1)
    for k,z in enumerate(ww,1):
        K*=z
        L=((K/T).ln()/k).exp()
        if k==len(ww) or ww[k]>=L-eps:break
    q=tuple(min(D(1),dec(z)/L) for z in w)
    assert abs(prod(q)-T)<eps
    return T*sum(dec(z)*(1/v-1) for z,v in zip(w,q)),q
def g(w,p):return water(tuple(w),max(p,1-p))[0]
def minority(y):return min(y,1-y)
Nchord=0
rng=Random(441)
for ix in range(56):
    ww=tuple(Q(rng.randint(1,14),rng.randint(1,8)) for _ in range(rng.randint(2,6)))
    l=max(ww); ii=ww.index(l); other=ww[:ii]+ww[ii+1:]
    for a in range(1,16):
        for b in range(a,17):
            p=Q(a,16); m=Q(b,16)
            r=dec(l*(m-p))+dec(p/m)*g(other,m)
            assert r+eps>=g(ww,p)
            Nchord+=1

def allsets(atomweights,w):
    # Positive integer atoms. Common denominator is the product of row sums.
    d=len(w); v=list(product(*(range(len(s)) for s in atomweights)))
    mass=[prod(atomweights[i][u[i]] for i in range(d)) for u in v]
    den=sum(mass)
    assert den==prod(map(sum,atomweights))
    fs=[]
    for i in range(d):
        groups={}
        for j,u in enumerate(v):
            key=u[:i]+u[i+1:]
            groups.setdefault(key,[]).append(j)
        fs.append([((sum(1<<j for j in vj)),sum(mass[j] for j in vj)) for vj in groups.values()])
    S=1<<len(v); T=[0]*S
    for A in range(1,S):
        b=A&-A;T[A]=T[A^b]+mass[b.bit_length()-1]
    eq=0
    for A in range(1,S-1):
        p=Q(T[A],den)
        z=sum(wi*sum(min(T[A&M],s-T[A&M]) for M,s in fi) for wi,fi in zip(w,fs))
        h=g(w,p)
        zz=dec(Q(z)/den)
        assert zz+eps>=h,(atomweights,w,A,p,zz,h)
        if abs(zz-h)<eps:
            eq+=1
            cand=([A] if 2*T[A]>den else [S-1-A] if 2*T[A]<den else [A,S-1-A])
            Ws=water(tuple(w),max(p,1-p))[1]
            def shape(B):
                ps=[{u[i] for j,u in enumerate(v) if B>>j&1} for i in range(d)]
                if prod(map(len,ps))!=B.bit_count():return False
                ans=[Q(sum(atomweights[i][j] for j in p),sum(atomweights[i])) for i,p in enumerate(ps)]
                return all(abs(dec(k)-z)<eps for k,z in zip(ans,Ws))
            assert any(shape(B) for B in cand)
    return S-2,eq

total=eq=0
cases=[(((3,1),(2,1)),(Q(3),Q(8,3))),
       (((3,1),(2,1),(1,1)),(Q(3),Q(8,3),Q(5))),
       (((1,1,2),(1,2)),(Q(1),Q(8))),
       (((1,2,3),(1,2,1)),(Q(2),Q(3))),
       (((1,1),(1,1),(1,1)),(Q(1),Q(1),Q(1))),
       (((1,1),(1,3),(1,2),(2,3)),(Q(2),Q(3),Q(7,5),Q(34,11)))]
for z,w in cases:
    a,b=allsets(z,w);total+=a;eq+=b

# Exact rational, nonbinary graph verification.
mu=[(Q(1,2),Q(1,4),Q(1,4)),(Q(1,3),Q(1,3),Q(1,3))]
edges=[((0,1,Q(5)),(1,2,Q(3,4))),((0,1,Q(5)),(1,2,Q(8,9)))]
z=list(product(range(3),repeat=2))
edges2=[]
for i,ee in enumerate(edges):
    for u,v,w in ee:
        for j,m in enumerate(mu[1-i]):
            a,b=((u,j),(v,j)) if i==0 else ((j,u),(j,v))
            edges2.append((z.index(a),z.index(b),w*m))
best=None; matches=[]
for mask in range(1,(1<<len(z))-1):
    p=sum(mu[0][u]*mu[1][v] for j,(u,v) in enumerate(z) if (mask>>j)&1)
    cost=sum(w for u,v,w in edges2 if ((mask>>u)^(mask>>v))&1)/minority(p)
    if best is None or cost<best:best=cost; matches=[]
    if cost==best:matches.append(mask)
assert best==Q(7,3) and set(matches)=={27,484}
print(f"{Nchord} analytic chord checks; {total} exact rational fibers with decimal profile, {eq} equality sets")
print(f"Two nonbinary weighted path factors, 510 exact cuts, Cheeger={best}, equality masks {matches}")
