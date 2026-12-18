#!/usr/bin/env python3
"""TV #385: rooted/anchored projection and dyadic unweighting."""
from fractions import Fraction as F
from functools import lru_cache
from random import Random


@lru_cache(None)
def wlist(q):
    W=[F(1)]*(1<<len(q))
    for x in range(1,len(W)):
        i=(x&(-x)).bit_length()-1
        W[x]=W[x^(1<<i)]*q[i]
    return tuple(W)


def scores(B,q):
    W=wlist(tuple(q))
    return [sum(W[x] if x>>i&1 else -q[i]*W[x] for x in B) for i in range(len(q))]


def oldsum(B,q):
    return sum(s/(1+x) for s,x in zip(scores(B,q),q))


def uc(B):
    return all(x|y in B for x in B for y in B)


def projection_test(fs,q_s,q_j):
    # fibers indexed by the exact outside set; all high fibers are anchored.
    a,b=len(q_s),len(q_j)
    M=1<<a
    assert 0 in fs
    assert all(M-1 in B for o,B in fs.items() if o)
    mu=sum(1/(1+x) for x in q_s)
    W0,W1=wlist(q_s),wlist(q_j)
    W=sum(W0)
    vals={o:W-sum(W0[y] for y in B) for o,B in fs.items()}
    F0={y|(o<<a) for o,B in fs.items() for y in B}
    d=scores(F0,q_s+q_j)
    p=scores(set(fs),q_j)
    T=sum(W1[o]*vals[o] for o in fs if o)
    H=sum(d[i]/(1+q_s[i]) for i in range(a))
    for j in range(b):
        rhs=W*p[j]+q_j[j]*vals[0]-sum(W1[o]*vals[o]*(1 if o>>j&1 else -q_j[j])
                                     for o in fs if o)
        assert d[a+j]==rhs
    if mu<1 and M-1 in fs[0]:
        assert H>=0
    if mu<1 and M-1 not in fs[0]:
        assert H>=(1-mu)*T-mu*vals[0]
        for j in range(b):
            assert d[a+j]>=W*p[j]+q_j[j]*vals[0]-(H+mu*vals[0])/(1-mu)
        if H<0 and min(q_j)>=mu/(1-mu):
            assert all(d[a+j]>W*p[j] for j in range(b))
    return d,p


def rooted_high(n,k,B):
    U=(1<<n)-1
    if U not in B:
        return False
    for y in range(U+1):
        if y in B or y.bit_count()<k:
            continue
        u=0
        for x in B:
            if x&y==x:
                u|=x
        if u==y:
            return False
    return True


def fibers_on(B,R,n):
    X=[i for i in range(n) if R>>i&1]
    Y=[i for i in range(n) if not R>>i&1]
    fs={}
    for row in B:
        a=sum(1<<j for j,i in enumerate(X) if row>>i&1)
        b=sum(1<<j for j,i in enumerate(Y) if row>>i&1)
        fs.setdefault(b,set()).add(a)
    return fs,X,Y


def structural(n,k,B,q):
    low=sorted([x for x in B if x.bit_count()<k])
    anc=[x for x in low if x.bit_count()==k-1]
    S=0
    for x in low:
        S|=x
    if anc or S.bit_count()>=k:
        R=anc[0] if anc else 0
        if not R:
            for x in low:
                R|=x
                if R.bit_count()>=k:
                    break
        assert R in B and k-1<=R.bit_count()<=2*k-3
        fs,X,Y=fibers_on(B,R,n)
        m=len(X)
        assert all((1<<m)-1 in C for C in fs.values())
        if m>=k:
            assert all(rooted_high(m,k,C) for C in fs.values())
        assert sum(scores(B,q)[i]/(1+q[i]) for i in X)>=0
        return "anchor"
    if not low or S==0:
        assert uc(B)
        return "already UC"
    fs,X,Y=fibers_on(B,S,n)
    assert uc(set(fs))
    assert all((1<<len(X))-1 in C for o,C in fs.items() if o)
    p=projection_test(fs,tuple(q[i] for i in X),tuple(q[i] for i in Y))
    d,_=p
    assert all(z<0 for z in d)==all(z<0 for z in scores(B,q))
    return "projection"


def finite_anchor(n,k,Q):
    if Q>=n-1:
        return True
    p=F(Q,Q+1)
    R=n-k+1
    return ((Q+1)*R>=n and n*p**(n-1)>=1
            and (n-3)*p>=(n-1)*(1-p**(n-3))
            and (n-2)*p>=(n-1)*(1-p**(n-2)))


def jensen_certificate(n,k,Q):
    if Q>=n-1:
        return True
    p=F(Q,Q+1)
    a=F(1,Q)
    if (Q+1)*(n-k+1)<n or n*p**(n-1)<1:
        return False
    for m in range(max(1,Q-1),n-1):
        gamma=F(m+1,n-1)
        c1=m+1-(m-1)*gamma
        c2=m+1+gamma
        if (1+a)**m*(2+a*c1)>m+2+a*c2:
            return False
    return True


def unweight(B,m):
    r=sum(m)
    starts=[sum(m[:i]) for i in range(len(m))]
    masks=[((1<<s)-1)<<i for s,i in zip(m,starts)]
    H={X for X in range(1<<r) if sum((1<<i) for i,M in enumerate(masks) if X&M) in B}
    q=tuple(F((1<<s)-1) for s in m)
    den=sum(wlist(q)[X] for X in B)
    assert len(H)==den
    for i in range(len(m)):
        freq=sum(wlist(q)[X] for X in B if X>>i&1)/den
        for j in range(starts[i],starts[i]+m[i]):
            assert F(sum(X>>j&1 for X in H),len(H))==freq*F(1<<(m[i]-1),(1<<m[i])-1)
    if uc(B):
        assert uc(H)
    return H


def main():
    rng=Random(385)
    for k in range(3,18):
        for r in range(k-1,2*k-2):
            assert finite_anchor(r,k,k)
            assert jensen_certificate(r,k,k-1)
    print("all finite residual anchor parameters checked",flush=True)
    for k,goal in [(3,5),(4,18),(5,52),(6,134),(7,325),(8,759),(9,1729),(10,3873)]:
        Q=2**(k-1)-1
        lo,hi=Q+1,Q*(k+2)
        assert not jensen_certificate(hi,k,Q)
        while hi-lo>1:
            m=(lo+hi)//2
            if jensen_certificate(m,k,Q):
                lo=m
            else:
                hi=m
        assert lo==goal
        print("Jensen finite window k,Q,n =",k,Q,lo,flush=True)
    regime={}
    for n in (3,4,5):
        U=(1<<n)-1
        masks=range(1<<U,1<<(U+1))
        if n==5:
            masks=rng.sample(masks,6000)
        for mask in masks:
            B={x for x in range(U+1) if mask>>x&1}
            for k in range(3,n+1):
                if rooted_high(n,k,B):
                    q=tuple(rng.choice((F(k-1),F(k),F(2*k))) for i in range(n))
                    tag=structural(n,k,B,q)
                    regime[tag]=regime.get(tag,0)+1
    print("structural exact trials",regime,flush=True)
    projections=0
    for a in [1,2,3]:
        for b in [1,2,3]:
            for _ in range(160):
                M=1<<a
                fs={0:{x for x in range(M) if rng.randrange(3)==0}}
                for o in range(1,1<<b):
                    if rng.randrange(3):
                        fs[o]={M-1}|{x for x in range(M-1) if rng.randrange(2)}
                q=tuple(rng.choice([F(1,4),F(1,2),F(1),F(2),F(3),F(7)]) for _ in range(a+b))
                projection_test(fs,q[:a],q[a:])
                projections+=1
    fs={0:{0,1,2}}
    fs.update({o:{0,1,2,3} for o in [1,2,4,7]})
    d,p=projection_test(fs,(F(3),F(3)),(F(1),F(1),F(1)))
    assert d==[-9,-9,-7,-7,-7] and p==[-1,-1,-1]
    d,p=projection_test({0:{0},1:{1}},(F(1,2),),(F(1,2),))
    assert d==[F(-1,4),F(-1,4)] and p==[0]
    print("projection trials and two signed controls",projections,flush=True)
    dyadic=0
    for d in (1,2,3):
        for mask in range(1,1<<(1<<d)):
            B={x for x in range(1<<d) if mask>>x&1}
            if uc(B):
                for _ in range(3):
                    m=tuple(rng.randrange(1,4) for i in range(d))
                    unweight(B,m)
                    dyadic+=1
    print("dyadic exact fibers",dyadic,flush=True)
    print("all checks passed")


if __name__=="__main__":
    main()
