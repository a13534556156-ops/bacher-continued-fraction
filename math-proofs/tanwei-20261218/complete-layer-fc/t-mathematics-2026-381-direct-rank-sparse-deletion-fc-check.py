#!/usr/bin/env python3
"""TV #381: direct rank identities and exact finite deletion certificates."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb
import random


@lru_cache(None)
def pref(n,j):
    b=total=1
    for t in range(1,j+1):
        b=b*(n-t+1)//t
        total+=b
    return total


def critical(d):
    if d==1:
        return 1
    n=d-1
    j,b,F=0,1,1
    while (n-j)*b>=F:
        j+=1
        b=b*(n-j+1)//j
        F+=b
    return j+1


@lru_cache(None)
def parameters(d,k):
    n=d-1
    F=pref(n,k-2)
    b=comb(n,k-1)
    D=d-k+1
    h=2*k-d
    a=(k-1)*b-F
    assert (k-1)*b==D*comb(n,k-2)
    c=Q(F,(k-1)*b)
    theta=Q(a,h*b)
    delta=Q(h)*(1-theta)
    assert c==1-theta*h/(k-1)
    return b,D,h,a,c,theta,delta


def all_uc(d):
    n=1<<d
    for mask in range(1,1<<n):
        B={x for x in range(n) if mask>>x&1}
        if all(x|y in B for x in B for y in B):
            yield B


def random_uc(d,rng):
    U=set(rng.sample(range(1<<d),rng.randrange(1,15)))
    B=set()
    for x in U:
        B.update({x}|{x|y for y in B})
    return B


def levels(d,B):
    n=1<<d
    Qup={x for x in range(n) if any(x&y==y for y in B)}
    T=Qup-B
    Z=set(range(n))-Qup
    u,z,mu,t=([0]*(d+1) for _ in range(4))
    V=0
    for x in T:
        j=x.bit_count()
        assert j>0
        p=[x^(1<<i) for i in range(d) if x>>i&1]
        q=[x|(1<<i) for i in range(d) if not x>>i&1]
        assert all(y in Qup for y in q)
        assert sum(y in B for y in p)<=1
        u[j]+=sum(y in B for y in q)
        z[j]+=not any(y in B for y in p)
        mu[j]+=sum(y in Z for y in p)
        t[j]+=1
    for x in B:
        V+=sum((x^(1<<i)) in Z for i in range(d) if x>>i&1)
    return T,u,z,mu,t,V


def gamma(d,r):
    return [Q(0)]+[Q(pref(d-1,j-1),(d-j)*comb(d-1,j-1)) for j in range(1,r)]


def direct(d,B):
    T,u,z,mu,t,V=levels(d,B)
    S=sum(2*x.bit_count()-d for x in B)
    assert S==V+sum(u)-sum(t)+sum(z)
    if T:
        r=max(x.bit_count() for x in T)
        g=gamma(d,r)
        for j in range(1,r):
            assert (d-j)*t[j]-j*t[j+1]==u[j]+z[j+1]-mu[j+1]
        a=(d-r)-Q(pref(d-1,r-1),comb(d-1,r-1))
        q=V+a*t[r]+sum((1-g[j])*u[j] for j in range(1,r))
        q+=sum((1-g[j-1])*z[j]+g[j-1]*mu[j] for j in range(1,r+1))
        assert q==S
    return T,u,z,mu,t,V,S


def cap_loss(d,k,B,data):
    T,u,z,mu,t,V,S=data
    b,D,h,a,c,theta,delta=parameters(d,k)
    g=gamma(d,k)
    assert g[k-1]==c
    q=V-delta*t[k]+sum((1-g[j])*u[j] for j in range(1,k))
    q+=sum((1-g[j-1])*z[j]+g[j-1]*mu[j] for j in range(1,k+1))
    q+=sum(mu[j]-(2*j-d)*t[j] for j in range(k+1,d+1))
    assert q==S


def omitted(d,k,B):
    layer={sum(1<<i for i in C) for C in combinations(range(d),k)}
    bad={x for x in layer if any((x|y) not in B for y in B)}
    return bad,layer-bad


def root_charges(d,k,B,T,bad,t):
    for Y in T:
        j=Y.bit_count()
        if j<k:
            continue
        roots=[i for i in range(d) if Y>>i&1 and not any(x&Y==x and x>>i&1 for x in B)]
        assert roots
        i=roots[0]
        assert sum(X&Y==X and X>>i&1 for X in bad)==comb(j-1,k-1)
        assert t[j]*comb(j-1,k-1)<=len(bad)*comb(d-k,j-k)
    

def sparse_limit(d,k,ell):
    b,D,h,a,c,theta,delta=parameters(d,k)
    if not (0<=ell<=k-2 and k+ell<=d):
        return None
    s=comb(k+ell,ell)
    if s>=b:
        return None
    nu=Q(k,ell+1)-1
    if nu<h+2*ell+1 or nu*min(c,(1-c)*D)<h+2-c:
        return None
    return s


def best(d,k):
    lo,hi=-1,min(k-2,d-k)+1
    while hi-lo>1:
        m=(lo+hi)//2
        if sparse_limit(d,k,m) is None:
            hi=m
        else:
            lo=m
    return lo,sparse_limit(d,k,lo) if lo>=0 else 0


def replay():
    Dsmall=0
    Charges=0
    ValidLocal=0
    rand=random.Random(381)
    for d in range(1,9):
        k=critical(d)
        if d<=4:
            batches=all_uc(d)
        else:
            batches=[random_uc(d,rand) for _ in range(350)]
            allhigh={x for x in range(1<<d) if x.bit_count()>=k}
            # Guarantee some dense, nearly truncated tests as well.
            for i in range(d):
                C={x for x in range(1<<d) if x>>i&1==0}
                batches.append(C|allhigh)
                batches.append(C|{x for x in allhigh if x.bit_count()!=k and x.bit_count()!=k+1})
                for x in allhigh:
                    if x.bit_count()==k and x>>i&1:
                        batches.append(C|(allhigh-{x}))
        for B in batches:
            data=direct(d,B)
            T,u,z,mu,t,V,S=data
            Dsmall+=1
            if d==1:
                continue
            for j in range(2,d+1):
                if j*2>d:
                    cap_loss(d,j,B,data)
                E,G=omitted(d,j,B)
                root_charges(d,j,B,T,E,t)
                Charges+=1
                if not E and j<=k:
                    assert S>=0
                if j==k and k<d:
                    b,D,h,a,c,theta,delta=parameters(d,k)
                    overlap=max((sum(X&Y==X for Y in E)
                              for X in range(1<<d) if X.bit_count()==k-1),default=0)
                    tall=all(sum(X&Y==X for X in G)>=2
                             for Y in range(1<<d) if Y.bit_count()==k+1)
                    if tall and overlap<=theta*D:
                        assert S>=0
                        ValidLocal+=1
                    for ell in range(min(k-2,d-k)+1):
                        U=sparse_limit(d,k,ell)
                        if U is not None and len(E)<=U:
                            assert S>=0
            # For d>=2, upper direction is exact at first rejected complete layer.
        if k<d:
            j=k+1
            fulli={x for x in range(1<<d) if not x&1 or x.bit_count()>=j}
            assert sum(2*x.bit_count()-d for x in fulli)<0
    print("exact score identities",Dsmall,"root charge checks",Charges,"local positives",ValidLocal,flush=True)
    unresolved=[5,8,13,16,21,26,31,36,38,43,48,50,55,57,62,69,71,78,85,94]
    print("dimensions missed by the earlier certificate:", [(d,critical(d)) for d in unresolved])
    for d in [20,56,95,96,100,121,371,993,1000,1536,2000,4096,10000,20000,100000]:
        k=critical(d)
        b,D,h,a,c,theta,delta=parameters(d,k)
        assert 0<=theta<1 and c<=1
        ell,s=best(d,k)
        print("d,k,best ell,universal sparse upper deletion,local count",
              d,k,ell,s,theta*D//1)
    print("all exact tests passed")


if __name__=="__main__":
    replay()
