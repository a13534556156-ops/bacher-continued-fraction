#!/usr/bin/env python3
"""TV #383 exact checks of a biased complete-layer threshold."""
from fractions import Fraction as F
from math import comb, log, sqrt, pi
from functools import lru_cache
from random import Random


def sumq(d,q):
    q=tuple(sorted(q))
    return [sum(q[:d-j],F(0)) for j in range(d)]


def coefficients(d,k,q):
    a=sumq(d,q)
    b=[F(0),F(1)]
    P=F(1)
    gam=[F(0)]
    for j in range(1,k):
        gam.append(P/(a[j]*b[j]))
        b.append(a[j]*b[j]/j)
        P+=b[-1]
    return a,b,gam


@lru_cache(None)
def cubeweights(q):
    M=1<<len(q)
    W=[F(1)]*M
    for x in range(1,M):
        i=(x&(-x)).bit_length()-1
        W[x]=W[x^(1<<i)]*q[i]
    return tuple(W)


def deficits(B,q):
    d=len(q)
    W=cubeweights(q)
    return [sum((W[x] if x>>i&1 else -q[i]*W[x]) for x in B) for i in range(d)]


def close(A):
    B=set()
    for x in A:
        B|={x}|{x|y for y in B}
    return B


def uc_small(d):
    m=1<<d
    for mask in range(1,1<<m):
        B={i for i in range(m) if mask>>i&1}
        if all(x|y in B for x in B for y in B):
            yield B


def edge_test(d,k,B,q):
    W=cubeweights(q)
    M=1<<d
    Q={y for y in range(M) if any(y&x==x for x in B)}
    T=Q-B
    assert all(x.bit_count()<k for x in T)
    r=k-1
    t,z,u,mu,raw=([F(0)]*(r+1) for _ in range(5))
    V=F(0)
    for x in B:
        V+=sum(W[x] for i in range(d) if x>>i&1 and x^(1<<i) not in Q)
    for y in T:
        j=y.bit_count()
        assert j>0
        downs=[y^(1<<i) for i in range(d) if y>>i&1]
        up=[y|(1<<i) for i in range(d) if not y>>i&1]
        assert sum(x in B for x in downs)<=1
        assert all(x in Q for x in up)
        t[j]+=W[y]
        z[j]+=W[y]*(not any(x in B for x in downs))
        mu[j]+=W[y]*sum(x not in Q for x in downs)
        u[j]+=sum(W[x] for x in up if x in B)
        raw[j]+=sum(W[x] for x in up)
    Score=sum(deficits(B,q))
    assert Score==V+sum(u)-sum(t)+sum(z)
    a,b,gam=coefficients(d,k,q)
    assert all(gam[j]<gam[j+1] for j in range(r))
    for j in range(1,r):
        assert raw[j]-j*t[j+1]==u[j]+z[j+1]-mu[j+1]
        assert a[j]*t[j]-j*t[j+1]<=u[j]+z[j+1]-mu[j+1]
    if r:
        rhs=(V+a[r]*(1-gam[r])*t[r]+sum((1-gam[j])*u[j] for j in range(1,r))
             +sum((1-gam[j-1])*z[j]+gam[j-1]*mu[j] for j in range(1,r+1)))
        assert Score>=rhs
        if len(set(q))==1:
            assert Score==rhs
    if gam[r]<=1:
        assert Score>=0
    return gam[r]<=1


def exact_cut(d,p):
    if d==1:
        return 1,None
    q=p/(1-p)
    A,B=q.numerator,q.denominator
    n=d-1
    f=P=1
    t=0
    prev=None
    while True:
        val=(n-t)*A*f-B*P
        if val<0:
            if prev is None:
                return 1,None
            x=F(t-1)+F(B*prev,B*prev-val)
            return t+1,x
        prev=val
        t+=1
        f=f*A*(n-t+1)//t
        P=B*P+f


def hetero_counterexample():
    p=(F(3,10),F(23,25),F(3,5));q=tuple(x/(1-x) for x in p)
    d=3;U=7
    B1={x for x in range(8) if not x&1}|{7}
    B2={x for x in range(8) if not x&2}|{7}
    C={x for x in range(8) if bool(x&1)==bool(x&4)}
    tests=[B1]*8+[B2]*2+[C]*8
    t=(1<<len(tests))-1
    S={0,U}|{(t<<d)|x for x in range(U+1)}
    for j,B in enumerate(tests):
        tag=(t^(1<<j))<<d
        S|={tag|x for x in B}
    assert len(S)==92 and all(x|y in S for x in S for y in S)
    W=cubeweights(q)
    total=sum(W[x&7] for x in S)
    freq=[sum(W[x&7] for x in S if (x>>i)&1)/total for i in range(d)]
    assert all(v<u for v,u in zip(freq,p))
    assert sum(p[j]*p[k] for j,k in [(0,1),(0,2),(1,2)])==F(126,125)
    print("heterogeneous true control",len(S),[str(x) for x in freq])


def equal_low_bias_control():
    # p=1/3 on all four coordinates; singleton outer tags have actual nonunit weight.
    B1={0,2,3}; B2={0,1,3}; U={0,3}
    S=U | {4|x for x in B1} | {8|x for x in B2} | {12|x for x in range(4)}
    assert all(x|y in S for x in S for y in S)
    W=cubeweights((F(1,2),)*4)
    total=sum(W[x] for x in S)
    frequencies=[sum(W[x] for x in S if x>>i&1)/total for i in (0,1)]
    assert all(z<F(1,3) for z in frequencies)
    print("homogeneous true control",len(S),[str(v) for v in frequencies])


def main():
    rng=Random(383)
    tests=0
    positives=0
    comparisons=0
    for d in range(1,7):
        U=(1<<d)-1
        Bs=list(uc_small(d)) if d<=4 else [close(rng.sample(range(U+1),rng.randint(1,11))) for _ in range(200)]
        odds=[(F(p),)*d for p in (F(1,7),F(1,3),F(1,2),F(3,4),1,F(4,3),2,3,7)]
        for _ in range(5):
            odds.append(tuple(rng.choice((F(1,4),F(1,2),F(1),F(5,4),F(3,2),F(2),F(4))) for _ in range(d)))
        if d==4:
            odds.append(tuple(map(F,(F(1,4),F(5,4),F(3,2),F(2)))))
            assert coefficients(4,3,odds[-1])[-1][-1]<=1
            assert coefficients(4,3,(min(odds[-1]),)*4)[-1][-1]>1
        for q in odds:
            if len(set(q))==1:
                cutoff,_=exact_cut(d,q[0]/(1+q[0]))
                for k in range(1,d+1):
                    _,_,C=coefficients(d,k,q)
                    assert (C[-1]<=1)==(k<=cutoff)
                    B0={x for x in range(U+1) if not x&1 or x.bit_count()>=k}
                    assert (sum(deficits(B0,q))>=0)==(k<=cutoff)
                    comparisons+=1
            for B in Bs:
                if U not in B:
                    continue
                for k in range(1,d+1):
                    A={x for x in range(U+1) if x.bit_count()>=k}
                    if not all(x|a in B for x in B for a in A):
                        continue
                    tests+=1
                    positives+=edge_test(d,k,B,q)
    print("weighted tests",tests,"positives",positives,"sharp cutoff controls",comparisons)
    hetero_counterexample()
    equal_low_bias_control()
    for p in (F(1,5),F(1,3),F(1,2),F(2,3),F(4,5)):
        v=[]
        for d in [100,1000,10000,30000]:
            k,x=exact_cut(d,p)
            assert k-2<=x<k-1
            n=d-1
            pp=float(p)
            L=log(n)+log(pp/(2*pi*(1-pp)))
            t0=n*pp+sqrt(n*pp*(1-pp)*L)+(1-2*pp)*L/6-.5
            v.append((k,round(float(x)-t0,5)))
        print("d=100,1000,10000,30000, p =",p,"(k*, interpolation minus 3 terms):",v)
    print("all exact tests passed; floating interpolation columns diagnostic only")


if __name__=="__main__":
    main()
