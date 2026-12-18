#!/usr/bin/env python3
"""TV #358 exact finite controls (standard library, no data)."""
from fractions import Fraction as Q
from itertools import product
from math import log2, log


def uc(a):
    return all(x|y in a for x in a for y in a)


def root_tests(s):
    C=1<<s
    for z in range(1<<(C-1),1<<C):
        b={x for x in range(C) if z>>x&1}
        if uc(b):
            yield b


def capacity(s, a, b, slope, intercept):
    checked=tight=0
    for f in root_tests(s):
        k={x for x in range((1<<s)-1) if x not in f and all(x|y in f for y in f)}
        load=sum(a[x.bit_count()] for x in f if x!=(1<<s)-1)+sum(b[x.bit_count()] for x in k)
        bound=sum(intercept+slope*Q(2*x.bit_count()-s,s) for x in f)
        assert load<=bound,(f,load,bound)
        checked+=1
        tight+=(load==bound)
    return checked,tight


def phi(s,d,h):
    C=1<<s
    top=1<<d
    a=Q((s-h)*(1<<h)-s,s*((1<<h)+1))
    assert a>0
    u=Q(top-1,C-1+top)
    P=Q(d*(C-1),C-1+top)
    assert Q(0)<=u<=1 and 0<=P<=d
    t=a/(a+u)
    assert -a*(1-t)+t*u==0
    return t*P


def explicit(s,d,h,m):
    C=1<<s
    J=(1<<d)-1
    core=(1<<s)-1
    root0={core,*range(1<<h)}
    a={x|(z<<s) for x in root0 for z in range(1<<m)}
    b={x|(z<<s) for x in range(C) for z in range(1<<m)
       if x==core or z&J==0}
    def eval(f):
        N=len(f)
        u=sum(Q(2*(x&core).bit_count()-s,s*N) for x in f)
        P=Q(sum(m-2*(x>>s).bit_count() for x in f),N)
        assert uc(f)
        assert all(x|core in f and all(x|core|1<<(s+j) in f for j in range(m)) for x in f)
        return u,P
    (u0,p0),(u1,p1)=eval(a),eval(b)
    assert u0<0 and p0==0 and u1>0
    assert p1*(-u0)/(u1-u0)==phi(s,d,h)


def compress(f,m):
    current={x:x for x in f}
    for j in range(m):
        tag=1<<j
        p=set(current.values())
        current={x:(y if y|tag in p else y|tag) for x,y in current.items()}
    return current


def interval(x,y):
    k=y^x
    while True:
        yield x|k
        if not k: break
        k=(k-1)&(y^x)


def check_joint_ledger(s,m):
    from random import Random
    rng=Random(357+m)
    C=1<<s
    top=C-1
    gs=[top]+[top|(1<<(s+j)) for j in range(m)]
    for k in range(1,9):
        for _ in range(15):
            F=set(rng.sample(range(1<<(s+m)),k))
            while True:
                nextF=F|{x|y for x,y in product(F,F)}|{x|g for x,g in product(F,gs)}
                if nextF==F:break
                F=nextF
            A=[{z for z in range(1<<m) if x|(z<<s) in F} for x in range(C)]
            B=[{x for x in range(C) if x|(z<<s) in F} for z in range(1<<m)]
            a=(0,0,1)
            b=(1,1,Q(1,3))
            costs=[Q(0)]*(1<<m)
            M=0
            for x,f in enumerate(A[:-1]):
                intervals=set()
                i=x.bit_count()
                for z,zp in compress(f,m).items():
                    if z==zp: continue
                    I=set(interval(z,zp))
                    assert not intervals&I and I&f=={z}
                    intervals|=I
                    costs[z]+=a[i]
                    d=(zp^z).bit_count()
                    M+=d
                    assert d<=a[i]+b[i]*(len(I)-1)
                    for zz in I-{z}:
                        assert all(x|y in B[zz] for y in B[zz])
                        costs[zz]+=b[i]
            for z,g in enumerate(B):
                assert costs[z]<=sum(3*x.bit_count()-4 for x in g)
            D=sum(m-2*(x>>s).bit_count() for x in F)
            assert D<=M<=sum(costs)
            for x,f in enumerate(A):
                if f:
                    assert sum(m-2*z.bit_count() for z in f) <= len(f)*log2(len(A[-1])/len(f))+1e-10


if __name__=='__main__':
    for d in range(1,100):
        assert d<=(1<<d)-1 and d<=1+Q((1<<d)-1,3)
        assert phi(3,d,1)<=Q(7,18)
    assert phi(3,1,1)==Q(7,18)
    print("Two-point and three-point finite root controls:",
          capacity(2,(0,0),(1,1),Q(3),Q(0)),
          capacity(3,(0,0,1),(1,1,Q(1,3)),Q(9,2),Q(1,2)))
    for m in range(1,6): check_joint_ledger(3,m)
    print("600 direct joint compression-ledger controls.")
    explicit(3,1,1,2)
    explicit(4,2,2,3)
    explicit(5,2,1,3)
    assert phi(5,2,1)==Q(31,25)>1
    print("Five old points and two active leaves yield",phi(5,2,1),"> 1.")
    for s in range(4,401):
        ell=(s-1).bit_length()
        d=s-ell
        assert 1<=d<=s and 1<<d <= Q(1<<s,s)
        lo=phi(s,d,ell)
        assert lo>=s-log2(s)-9
    print("Sample lower envelope bounds pass; asymptotic upper constant is",
          round(-log2(log(2))-1/log(2),8))
