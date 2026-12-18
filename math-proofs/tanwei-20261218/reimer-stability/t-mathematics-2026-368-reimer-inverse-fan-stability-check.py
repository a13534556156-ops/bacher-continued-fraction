#!/usr/bin/env python3
"""TV #368: integer checks on inverse compression and a genuinely tied weighted fan."""
from fractions import Fraction as Q
from itertools import product


def uc(A):
    return all(x|y in A for x in A for y in A)


def compress(A,m):
    D={x:x for x in A}
    for j in range(m):
        b=1<<j
        pool=set(D.values())
        D={x:(y if y|b in pool else y|b) for x,y in D.items()}
    return D


def interval(x,y):
    d=t=y^x
    while True:
        yield x|t
        if not t:return
        t=(t-1)&d


def inverse(A,m):
    D=compress(A,m)
    V=set(D.values())
    border={(y^(1<<j),y) for y in V for j in range(m) if y^(1<<j) not in V}
    edges=set()
    mesh=set()
    for x,y in D.items():
        I=set(interval(x,y))
        assert not mesh&I
        mesh|=I
        for j in range(m):
            if (x^y)>>j&1:edges.add((y^(1<<j),y))
    assert len(edges)==sum((x^y).bit_count() for x,y in D.items()) and edges<=border
    slack=len(border)-len(edges)
    for c in range(1<<m):
        K={x for x in range(1<<m) if x&c==c}
        Kminus={x for x in range(1<<m) if not x&c}
        a,b=len(V-K),len(K-V)
        assert len(A^Kminus)<=3*(a+b)+2*slack
        if a==b==slack==0:assert A==Kminus


def tied():
    pi=(Q(3,10),Q(1,5),Q(3,10),Q(1,5)) # old Bernoulli p=(2/5,1/2).
    r=sum(pi[:3])
    c=(1-r)/r
    assert c==Q(1,4)
    best=[d for d in range(8) if Q(d,1+c*(1<<d))==Q(1)]
    assert best==[2,3]
    absent=(7,3,6,0)
    m=4
    F={(x,z) for x in range(4) for z in range(1<<m) if not z&absent[x]}
    assert all((x|y,z|w) in F for (x,z),(y,w) in product(F,F))
    assert all((3,z) in F and all((3,z|1<<j) in F for j in range(m)) for (x,z) in F)
    N=sum(pi[x] for x,z in F)
    P=sum(pi[x]*(m-2*z.bit_count()) for x,z in F)/N
    assert P==1
    for i in range(2):
        p=sum(pi[x] for x,z in F if x>>i&1)/N
        assert p>sum(pi[x] for x in range(4) if x>>i&1)
    print('biased genuine adjacent-depth tie: P=',P,'old scores strictly above their reference')


if __name__=='__main__':
    for m in range(1,5):
        count=0
        for q in range(1,1<<(1<<m)):
            A={x for x in range(1<<m) if q>>x&1}
            if not uc(A):continue
            inverse(A,m)
            count+=1
        print('m=',m,': inverse inequality on',count,'nonempty UC families')
    tied()
