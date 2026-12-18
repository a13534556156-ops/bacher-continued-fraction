#!/usr/bin/env python3
"""Exact controls for rank-to-upper-shadow stability and neutral templates."""
from fractions import Fraction as F
from itertools import combinations
from math import log2

def uc(A):
    return all(x|y in A for x,y in combinations(A,2))

def all_uc(d):
    for label in range(1,1<<(1<<d)):
        A={x for x in range(1<<d) if label>>x&1}
        if uc(A):yield A

def above(A,d):
    return {y for y in range(1<<d) if any(x&y==x for x in A)}

def rise(A,d):
    im={x:x for x in A}
    for j in range(d):
        bit=1<<j; cur=set(im.values())
        im={x:((y|bit) if (y|bit) not in cur else y) for x,y in im.items()}
    return im

def deficit2(A,d):
    return sum(d-2*x.bit_count() for x in A)

for d in range(1,5):
    full=(1<<d)-1
    cnt=equality=0
    for A in all_uc(d):
        Q=above(A,d);r=len(Q)-len(A)
        im=rise(A,d);P=set(im.values())
        W=sum((x^z).bit_count() for x,z in im.items())
        b=sum(z^(1<<i) not in P for z in P for i in range(d) if z>>i&1)
        D=deficit2(A,d)
        assert D==2*W-b
        assert D<=W<=r
        if r and D==r:
            equality+=1
            assert A in [{x for x in range(full+1) if x&(1<<j)==0} for j in range(d)]
        cnt+=1
    print(d,'families',cnt,'nontrivial equality',equality)

def tail(d,c,k,j):
    m=d-c
    return F(sum(2*(j+y.bit_count())-d
                 for y in range(1<<m) if j+y.bit_count()>=k),2*(1<<m))

cts=0
for c in range(1,4):
    for A in all_uc(c):
        Q=above(A,c)
        r=len(Q)-len(A)
        for m in range(1,5):
            d=c+m
            for k in range(max(c+1,d//2+1),d+1):
                B={(y<<c)|x for x in Q for y in range(1<<m)
                   if x in A or x.bit_count()+y.bit_count()>=k}
                assert uc(B)
                assert all((x|y) in B for x in B
                           for y in range(1<<d) if y.bit_count()>=k)
                assert all(tail(d,c,k,j)<=tail(d,c,k,j+1) for j in range(c))
                actual=-F(deficit2(B,d),2*(1<<m))
                identity=-F(deficit2(A,c),2)+sum((tail(d,c,k,x.bit_count()) for x in Q-A),F(0))
                assert actual==identity
                assert actual>=r*(tail(d,c,k,0)-F(1,2))
                cts+=1
print('neutral templates',cts)

for d in (8,16,32,128,1024):
    Mhalf=1<<(d-1)
    delta=F(1,Mhalf+1)
    eps=F(d-1,2*(Mhalf-1))
    print('sharp rate',d,'delta*log(1/eps)/eps',float(delta/eps)*log2(1/eps))
print('PASS')
