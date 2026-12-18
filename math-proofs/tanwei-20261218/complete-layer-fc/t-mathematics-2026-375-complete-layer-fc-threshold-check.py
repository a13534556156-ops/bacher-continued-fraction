#!/usr/bin/env python3
"""Finite replay of the complete-layer FC bounds (Tanwei #375)."""
from fractions import Fraction
from itertools import combinations
from math import comb, log, pi

def L(n,r):
    if r<0:return Fraction(n,2)+1
    if r>=n:return Fraction(0)
    return Fraction(n*comb(n-1,r),2*sum(comb(n,j) for j in range(r+1)))

def closed(A):
    return all(x|y in A for x,y in combinations(A,2))

def compress(B,d):
    f={x:x for x in B}
    for j in range(d):
        c=set(f.values()); i=1<<j
        f={x:(y|i if y|i not in c else y) for x,y in f.items()}
    return f

def centered(D,d):
    return sum(d-2*x.bit_count() for x in D)

counts=0
for d in range(1,5):
    M=1<<d; C=set(range(M))
    # rank-k closure, nonFC iff some stable B has negative centered share
    thresholds={k:True for k in range(1,d+1)}
    direct={k:True for k in range(1,d+1)}
    stable=0
    for v in range(1,1<<M):
        B={x for x in C if v>>x&1}
        if not closed(B):continue
        Q={y for y in C if any(x&y==x for x in B)}
        rising=compress(B,d)
        P=set(rising.values())
        Z0=C-Q; Z1=C-P
        assert Z0<=Z1
        R=Z1-Z0
        W=sum((x^y).bit_count() for x,y in rising.items())
        assert W<=len(R)
        for k in range(1,d+1):
            U={x for x in C if x.bit_count()>=k}
            if not all((x|y) in B for x in B for y in U):continue
            stable+=1
            r=k-1
            assert all(x.bit_count()<=r for x in R)
            assert Fraction(centered(Z1,d),2)>=len(R)*L(d,r)
            if L(d,r)>=1 or r*2<=d:
                assert centered(B,d)<=0
            if centered(B,d)>0:
                thresholds[k]=False
                if U<=B:direct[k]=False
            if U<=B and k>=2 and L(d-1,k-2)>=Fraction(1,2):
                assert centered(B,d)<=0
    for k in range(2,d+1):
        assert direct[k]==(L(d-1,k-2)>=Fraction(1,2))
    assert direct[1]
    counts+=stable
    print(d,'stable tests',stable,'exact small k*',max(k for k,v in thresholds.items() if v))
print('total stable tests',counts)

# Extend a genuinely adverse test to an actual family with all of its original
# coordinates below 1/2; verify every union using integer bitsets.
for d in (3,4,5,6):
    for k in (d-1,d):
        if L(d-1,k-2)>=Fraction(1,2):continue
        M=1<<d
        U={x for x in range(M) if x.bit_count()>=k}
        b=[{x for x in range(M) if not x&(1<<i)}|U for i in range(d)]
        base=sum(x.bit_count() for x in b[0])
        g=Fraction(d*len(b[0]),2)-base
        assert g== Fraction(centered(b[0],d),2)
        boost=sum(bool(x&1) for x in U)-Fraction(len(U),2)
        copies=boost//g+1
        extmask=((1<<(copies*d))-1)<<d
        F=set(U)|{x|extmask for x in range(M)}
        for i in range(d):
            for j in range(copies):
                tag=extmask^(1<<(d+i*copies+j))
                F|={x|tag for x in b[i]}
        assert closed(F)
        assert all(2*sum(bool(x&(1<<i)) for x in F)<len(F) for i in range(d))
        print('explicit actual extension',d,k,'copies',copies,'rows',len(F))

# exact finite windows, using integer binomial recurrences
def max_r(n,a,b):
    # Largest r where L(n,r)>=a/b.
    curr=1; pref=0; cut=-1
    for r in range(n+1):
        pref+=curr
        if b*(n-r)*curr>=2*a*pref:
            cut=r
        else:break
        if r<n:curr=curr*(n-r)//(r+1)
    return cut
for d in (16,32,64,128,256,512,1000,10000):
    lo=max(d//2+1,max_r(d,1,1)+1)
    hi=max_r(d-1,1,2)+2
    assert lo<=hi
    print('window',d,lo,hi,
          4*(lo-d/2)**2/d-log(d),
          4*(hi-d/2)**2/d-log(d))
print('limiting bracket constants',-log(8*pi),-log(2*pi))
print('PASS')
