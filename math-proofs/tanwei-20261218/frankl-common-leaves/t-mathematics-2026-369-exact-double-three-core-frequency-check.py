#!/usr/bin/env python3
"""TV #369: two disjoint triple roots, doubled guard certificate."""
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
    thick=0;thinchecks=0;eq=0;minthin=10**9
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
            big=B|S|D
            guard=min(sum(126*x.bit_count()-168 for x in Z) for Z in FS if big<=Z)
            thin=B in (frozenset((0,j,7)) for j in (1,2,4))
            case=bool(S) and any(S|D<={0,j} and all(x|y in B for x in (0,j,7) for y in B) for j in (1,2,4))
            demand=Q(24,7)*(len(S)+len(D)+(0 if thin else len(B)-1)+(len(S) if case else 0))
            margin=capacity-load+Q(guard,7)-demand
            assert margin>=0
            if case:
                thinchecks+=1
                minthin=min(minthin,margin)
                assert margin>0
            if not margin:
                eq+=1
                if B==frozenset((7,)):
                    assert S|D==set(range(7)) and guard==168
                elif thin:
                    assert not S and not D and guard==0
                else:
                    assert len(B)==8 and not S and not D and guard==168
            thick+=1
    assert min_slack==0 and count['tight']>0
    assert thick==5862 and thinchecks==249 and eq==13 and minthin==Q(618,7)
    print('Improved local controls:',thick,thinchecks,eq,'minimum thin slack',minthin)
    print('Orbit table:',len(reps),'orbits;',len(FS),'labelled fibres;',dict(count))



def algebra():
    from math import gcd
    g=Q(49,142)
    L=9*g
    assert Q(7,18)/(1+Q(8,63))==g and Q(7,2)/(1+Q(8,63))==L
    assert g+L<Q(4)
    assert Q(49,79)==g+L*Q(7,79)
    assert 0==g-L/9
    for m in range(4,19):
        U=1<<m
        kth= (g*(76*U-8)-m)/(2*(m+L))
        alpha=Q(1,2)-g/(2*(m+L))
        if (m+7)%3==0:
            assert not any(((7*m+49)*b+2)%18==0 for b in range(1,19))
            continue
        b=next(b for b in range(1,19) if ((7*m+49)*b+2)%18==0)
        a=((7*m+49)*b+2)//18
        N=81*U*a+Q(79*m*U*b,2)+67*U+1
        old=36*U*a+Q(43*m*U*b,2)+34*U
        leaf=Q(81*U*a,2)+Q((79*m-49)*U*b,4)+Q(67*U,2)
        assert old==leaf
        assert old/N==alpha+kth/N
    for k in range(3,31):
        r=Q(7,8)**k;q=Q(2,3)**k
        g=7*r/(14+2*r)
        uj=(6*q-2)/(9*(2-q));pj=q/(2-q)
        uf=r/(7*(2-r));pf=r/(2-r)
        sharp=(pf*(-uj)+pj*uf)/(uf-uj)
        assert (sharp>g)==(k>=7)
    print('Exact double-root affine line, sharp finite-size budgets for solvable residues, and k>=7 gate transition.')
if __name__=='__main__':
    certificate()
    algebra()
