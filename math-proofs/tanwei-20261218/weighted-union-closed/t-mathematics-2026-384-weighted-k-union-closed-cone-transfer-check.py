#!/usr/bin/env python3
"""TV #384: complements, weighted cone transfer, and finite Phan windows."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, log
from itertools import combinations
from random import Random


def prod(xs):
    ans=F(1)
    for x in xs:
        ans*=x
    return ans


def number(x):
    return x.bit_count()


def rooted_high(d,k,B):
    M=1<<d
    if M-1 not in B:
        return False
    for y in range(M):
        if number(y)<k or y in B:
            continue
        u=0
        for x in B:
            if x&y==x:
                u|=x
        if u==y:
            return False
    return True


def close(A):
    B=set()
    for x in A:
        B|={x}|{x|y for y in B}
    return B


@lru_cache(None)
def cube_weights(q):
    out=[F(1)]*(1<<len(q))
    for x in range(1,len(out)):
        i=(x&(-x)).bit_length()-1
        out[x]=out[x^(1<<i)]*q[i]
    return tuple(out)


def deficits(B,q):
    d=len(q)
    W=cube_weights(tuple(q))
    return [sum(W[x] if x>>i&1 else -q[i]*W[x] for x in B) for i in range(d)]


def high_cones(d,k,B,q):
    U=(1<<d)-1
    G={U^x for x in range(U+1) if x not in B}
    if not G:
        return False,0
    a=tuple(1/t for t in q)
    a0=max(a)
    S=sum(a)
    mu=sum(t/(1+t) for t in a)
    M=int(S/a0)-1
    Wa=cube_weights(a)
    weighted={x:Wa[x] for x in G}
    b=[F(0)]*(d+1)
    for x in G:
        b[number(x)]+=weighted[x]
    routes=0
    for ell in range(1,min(M,d-k)+1):
        lo={x for x in G if number(x)==ell}
        for x in lo:
            extra={i for i in range(d) if not x>>i&1
                   and all(y in G for y in range(U+1) if y&x==x and not y>>i&1)}
            assert extra
            routes+=1
        for j in range(ell,M+1):
            assert b[j]*comb(M,ell)*a0**ell>=b[ell]*comb(M,j)*a0**j
    r=a0/(1+a0)
    ok=(mu<=1 or (M>=1 and mu<=min(d-k+1,M*r/(1-(1-r)**M))))
    D=deficits(B,q)
    total=sum(b)
    assert sum(a[i]/(1+a[i])*D[i] for i in range(d))==prod(q)*(sum(number(x)*v for x,v in weighted.items())-mu*total)
    if ok:
        assert sum(a[i]/(1+a[i])*D[i] for i in range(d))>=0
    if len(set(q))==1:
        condition=(1-r)**(d-1)*d>=1 and d*r<=d-k+1
        if condition:
            assert sum(D)>=0
    return ok,routes


@lru_cache(None)
def finite_certificate(n,k,Q):
    Q=F(Q)
    if Q>=n-1:
        return True
    p=Q/(Q+1)
    R=n-k+1
    if Q<2 or (Q+1)*R<n:
        return False
    if n*p**(n-1)<1:
        return False
    # f(m)=m*p/(1-p^m)-m decreases in m. Only the last two bins matter.
    if n>=4 and (n-3)*p < (n-1)*(1-p**(n-3)):
        return False
    if n>=3 and (n-2)*p < (n-1)*(1-p**(n-2)):
        return False
    return True


def uniform_rank_controls():
    d,k=12,4
    U=(1<<d)-1
    B={x for x in range(U+1) if not x&1} | {U}
    D=deficits(B,(F(3),)*d)
    assert sum(D)<0 and all(D[i]>0 for i in range(1,d))
    # Symmetric sharp obstruction from omitting the rank just below k.
    d,k=8,7
    U=(1<<d)-1
    B={x for x in range(U+1) if number(x)!=k-1}
    assert rooted_high(d,k,B) and all(x in B for x in range(U+1) if number(x)>=k)
    assert all(z<0 for z in deficits(B,(F(29,10),)*d))
    assert all(z==0 for z in deficits(B,(F(3),)*d))
    print("rank controls PASS")


def main():
    rng=Random(384)
    exacts=positives=routes=0
    for d in range(2,7):
        U=(1<<d)-1
        if d<=4:
            masks=range(1<<U,1<<(U+1))
            if d==4:
                masks=rng.sample(masks,3600)
            Bs=[{x for x in range(U+1) if y>>x&1} for y in masks]
        else:
            Bs=[close(rng.sample(range(U+1),rng.randrange(1,15)))|{U} for _ in range(350)]
            Bs += [{x for x in range(U+1) if number(x)>=k or rng.getrandbits(1)}
                   for k in range(2,d+1) for _ in range(60)]
        odds=[(F(x),)*d for x in [1,2,3,4,7,15]]
        for _ in range(5):
            odds.append(tuple(rng.choice([F(1),F(2),F(3),F(4),F(7),F(10)]) for _ in range(d)))
        for B in Bs:
            for k in range(2,d+1):
                if not rooted_high(d,k,B):
                    continue
                for q in odds:
                    ok,r=high_cones(d,k,B,q)
                    exacts+=1
                    positives+=ok
                    routes+=r
    print("explicit weighted trials, positives, rooted lower rows",exacts,positives,routes,flush=True)
    uniform_rank_controls()
    for k,expected in [(3,4),(4,12),(5,36),(6,96),(7,240),(8,574),(9,1337),
                        (10,3045),(11,6829),(12,15123)]:
        Q=2**(k-1)-1
        lo,hi=Q+1,max(Q+2,int(Q*(2+log(Q))))
        assert not finite_certificate(hi,k,Q)
        while hi-lo>1:
            n=(hi+lo)//2
            if finite_certificate(n,k,Q):
                lo=n
            else:
                hi=n
        assert lo==expected and not finite_certificate(lo+1,k,Q)
        print("k, Q, certified consecutive n",k,Q,lo,flush=True)
    # Exact heterogeneous rank-wall cases, via the three rational tests.
    for n,k in [(100,99),(1000,998),(2000,1997),(10000,9996)]:
        Q=F(k-1,n-k+1)
        assert finite_certificate(n,k,Q)
        print("exact heterogeneous common floor (n,k,Q)",n,k,str(Q),flush=True)
    print("all exact tests passed")


if __name__=="__main__":
    main()
