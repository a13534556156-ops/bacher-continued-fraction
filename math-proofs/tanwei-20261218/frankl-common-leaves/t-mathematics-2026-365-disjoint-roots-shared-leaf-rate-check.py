#!/usr/bin/env python3
"""TV #365: common-leaf disjoint-root certificate and gate controls."""
from fractions import Fraction as Q
from itertools import permutations,product
from collections import Counter
from math import lcm
from functools import lru_cache
# Orbit representatives: mask of old traces, then starting charges for traces 0,...,6.
# Charge unit = 1/54. Old ground uses bit masks a=1,b=2,c=4,T=7.
RAW = {
128:(0,0,0,0,0,0,0),129:(0,0,0,0,0,0,0),
130:(0,0,0,0,0,0,0),131:(0,0,0,0,0,0,0),
136:(0,0,0,16,0,0,0),137:(0,0,0,0,0,0,0),
138:(0,0,0,16,0,0,0),139:(0,0,0,15,0,0,0),
142:(0,0,0,16,0,0,0),143:(0,0,0,16,0,0,0),
152:(0,0,0,16,0,0,0),153:(0,0,0,0,0,0,0),
168:(0,0,0,16,0,16,0),169:(0,0,0,0,0,0,0),
170:(0,18,0,22,0,22,0),171:(0,0,0,15,0,15,0),
172:(0,0,0,16,0,16,0),173:(0,0,0,15,0,0,0),
174:(0,22,0,24,0,16,0),175:(6,23,0,16,0,15,0),
232:(0,0,0,16,0,16,16),233:(0,0,0,2,0,2,2),
234:(0,18,0,22,0,22,16),235:(0,0,0,18,0,18,24),
238:(0,24,24,24,0,18,18),239:(12,24,24,24,0,15,15),
254:(0,24,24,22,24,22,22),255:(24,24,24,24,24,24,24),
}
PERMS=[[sum(1<<p[i] for i in range(3) if x>>i&1)
        for x in range(8)] for p in permutations(range(3))]


def uc(a):
    return all(x|y in a for x in a for y in a)


def mask(a):
    return sum(1<<x for x in a)


def old_tests():
    out=[]
    for rm in range(128,256):
        A=frozenset(i for i in range(8) if rm>>i&1)
        if uc(A): out.append(A)
    return out


@lru_cache(maxsize=None)
def rate(A,x):
    assert x in A and x!=7
    rm,xp=min((mask(p[y] for y in A),p[x]) for p in PERMS)
    return RAW[rm][xp]


def comps(S,B):
    remain=set(S)
    out=[]
    while remain:
        C={remain.pop()}
        while True:
            L={y for y in remain if any(x|y not in B for x in C)}
            if not L:break
            C|=L
            remain-=L
        out.append(frozenset(C))
    return out


def certificate():
    FS=old_tests()
    reps={min(mask(p[y] for y in A) for p in PERMS) for A in FS}
    assert len(FS)==90 and reps==set(RAW)
    for A in FS:
        for x in A-{7}:
            assert 0<=rate(A,x)<=24
    for d in range(1,7):
        for a in range(25):
            assert a+d*(54-a)+d*(d-1)//2*24>=54*d
    count=Counter()
    min_slack=10**9
    guard_ratios=[]
    for B in FS:
        I=sorted(x for x in range(7) if x not in B and all(x|y in B for y in B))
        valid_sources=[A for A in FS if all(x|y in B for x in A for y in B)]
        local=sum(rate(B,x) for x in B-{7})
        capacity=sum(126*x.bit_count()-168 for x in B)

        @lru_cache(maxsize=None)
        def minimum(C,D):
            return min((sum(rate(A,x) for x in C)
                        for A in valid_sources if C<=A and
                        all(x in A or not any(y&x==y for y in A) for x in D)),
                        default=None)

        for pattern in product(range(3),repeat=len(I)):
            S={x for x,t in zip(I,pattern) if t==1}
            D=frozenset(x for x,t in zip(I,pattern) if t==2)
            if any(not any(x in A for A in valid_sources) for x in D):
                count['no-far-source']+=1
                continue
            v=[minimum(C,D) for C in comps(S,B)]
            if None in v:
                count['no-near-source']+=1
                continue
            load=local+54*len(S)-sum(v)+24*len(D)
            assert load<=capacity, (B,S,D,load,capacity)
            count['checked']+=1
            count['tight']+=load==capacity
            min_slack=min(min_slack,capacity-load)
            if S:
                required=B|S|D
                guard=min(sum(126*x.bit_count()-168 for x in Z) for Z in FS if required<=Z)
                guard_ratios.append(Q(capacity-load+Q(guard,7),54*len(S)))
    assert min_slack==0 and count['tight']>0
    assert min(guard_ratios)==Q(4,63)
    assert Q(7,18)/(1+min(guard_ratios))==Q(49,134)
    print('Two separate three-point roots: guard charge',min(guard_ratios),'upper',Q(49,134))
    print('Orbit table:',len(reps),'orbits;',len(FS),'labelled fibres;',dict(count))



def prodp(xs):
    q=1
    for x in xs:q*=x
    return q

def con(r,m,d):
    return Q(d*r,r+((1<<d)*(1-r)))

def gate(sizes,m,d):
    S=sum(sizes)
    roots=[]
    p=0
    for s in sizes:
        roots.append(((1<<s)-1)<<p)
        p+=s
    active=(1<<d)-1
    A={x|(y<<S) for x in range(1<<S) for y in range(1<<m)
       if not y&active or any(x&z==z for z in roots)}
    r=prodp(Q((1<<s)-1,1<<s) for s in sizes)
    assert uc(A)
    assert all(x|z|(1<<(S+j)) in A for x in A for z in roots for j in range(m))
    assert all(x|z in A for x in A for z in roots)
    v=Q(sum(m-2*(x>>S).bit_count() for x in A),len(A))
    assert v==con(r,m,d)
    if d==1:
        for z,s in zip(roots,sizes):
            pu=Q(sum(2*(x&z).bit_count() for x in A),s*len(A))-1
            assert pu==r/(((1<<s)-1)*(2-r))
    return v

if __name__=='__main__':
    certificate()
    for m in range(1,4):
        for d in range(m+1):
            for sizes in ((2,2),(3,3),(3,4)):
                gate(sizes,m,d)
    assert Q(7*Q(49,64),14+2*Q(49,64))==Q(49,142)
    for k in range(2,20):
        r=Q(7,8)**k
        assert max(con(r,10,d) for d in range(11))==Q(2*r,4-3*r)
    print('Exact gate controls passed; 49/142 <= Gamma(two triples) <= 49/134.')
