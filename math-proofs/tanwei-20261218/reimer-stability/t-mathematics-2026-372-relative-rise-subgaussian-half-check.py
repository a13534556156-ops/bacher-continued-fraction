#!/usr/bin/env python3
"""Standard-library finite controls for Tanwei #372."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import defaultdict
from math import log, sqrt

def rise(B,d):
    x={y:y for y in B}
    for i in range(d):
        bit=1<<i; curr=set(x.values())
        x={y:((z|bit) if (z|bit) not in curr else z) for y,z in x.items()}
    return x

def coupling(up,d):
    states={(0,0):Q(1)}
    for i in range(d):
        bit=1<<i; old=bit-1
        nxt=defaultdict(Q)
        for (y,q),mu in states.items():
            avail=[z for z in up if (z&old)==q]
            p=Q(sum(bool(z&bit) for z in avail),len(avail))
            assert p>=Q(1,2)
            for y1,q1,w in ((y,q,1-p),(y,q|bit,p-Q(1,2)),(y|bit,q|bit,Q(1,2))):
                if w:
                    nxt[y1,q1]+=mu*w
        states=nxt
    return states

def all_families(d,uc_only=False):
    for mask in range(1,1<<(1<<d)):
        B={x for x in range(1<<d) if mask >> x & 1}
        if not uc_only or all(x|y in B for x,y in combinations(B,2)):
            yield B

def rank(x,theta):
    return sum(w for i,w in enumerate(theta) if x>>i&1)

def moment(x,t):
    p=Q(1)
    for i,w in enumerate(t):
        if x>>i&1: p*=w
    return p

def verify(B,d):
    M=1<<d
    U={y for y in range(M) if all((x|y) in B for x in B)}
    assert U
    image=rise(B,d); inverse={z:x for x,z in image.items()}
    assert len(inverse)==len(B)
    c=coupling(inverse,d)
    Y=defaultdict(Q); Z=defaultdict(Q)
    for (y,z),p in c.items():
        assert y&z==y and (y not in U or y&inverse[z]==y)
        Y[y]+=p; Z[z]+=p
    assert Y=={x:Q(1,M) for x in range(M)}
    assert Z=={x:Q(1,len(B)) for x in inverse}
    for t in ((Q(2,3),)*d, tuple(Q(i+1,i+2) for i in range(d))):
        rhs=Q(len(B))
        for x in t: rhs*=1+x
        assert len(U)*sum(moment(x,t) for x in B)<=rhs
    h=M-len(U)
    if h:
        for theta in ((1,)*d,tuple(range(d))):
            center=Q(sum(theta),2)
            D=set(range(M))-U
            lhs=center-Q(sum(rank(x,theta) for x in B),len(B))
            bottom=sum(center-rank(x,theta) for x in D)/M
            bad=sum((p*(center-rank(inverse[z],theta)) for (y,z),p in c.items() if y in D),Q(0))
            assert lhs<=bad-bottom
            bound=Q(h,M)*sqrt(.5*log(M*M/(h*(M-h)))*sum(i*i for i in theta))
            assert float(bad)<=bound+1e-12
    return len(c)

for d in (1,2,3,4):
    count=branches=0
    for B in all_families(d,uc_only=d==4):
        branches+=verify(B,d)
        count+=1
    print(d,'families',count,'positive coupling entries',branches,flush=True)

# Rounded-down test constants are only used here as asymptotic controls.
for c,Npow in ((.145,False),(.29,True)):
    for dlog in (64,256,512,1024):
        import math
        # d=2**dlog. Work at abstract real scale without writing 2**d symbols.
        d=math.ldexp(1.,dlog//2)
        eta=c*(dlog**1.5)/d
        L=math.log2(1/eta)
        nlog=2*eta/L
        if Npow: nlog/=2
        logh=math.log2(1/nlog)
        scale=math.sqrt(2*math.log(2)*logh)
        ratio=nlog*d*scale/(logh-2)
        print("asymptotic proxy",c,Npow,dlog,ratio)
print('PASS')
