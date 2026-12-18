#!/usr/bin/env python3
"""TV #359: exact certificate/replay for all singleton-petal three-core fans."""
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
    assert min_slack==0 and count['tight']>0
    print('Orbit table:',len(reps),'orbits;',len(FS),'labelled fibres;',dict(count))


def small_exact(m,L,G,witness0,witness1):
    n=8*(1<<m)
    gs=[7|(8<<i) for i in range(m)]
    lv=[m-2*(x>>3).bit_count() for x in range(n)]
    uv=[Q(2*(x&7).bit_count()-3,3) for x in range(n)]
    qr=[Q(lv[x])-L*uv[x]-G for x in range(n)]
    d=lcm(*(v.denominator for v in qr))
    costs=[int(v*d) for v in qr]
    place=range(n//8)
    masks=range(256)
    vals=[[sum(costs[8*k+j] for j in range(8) if z>>j&1)
           for z in range(256)] for k in place]
    pos=sorted((x for x in range(n) if costs[x]>0),key=lambda x:-costs[x])
    pmsk=mask(pos)

    def bits(x):
        while x:
            b=x&-x
            yield b.bit_length()-1
            x^=b

    def maketable(x):
        return [[mask(set(x|(8*k+j) for j in bits(z))) for z in masks]
                for k in place]

    # Stability closure of one row; arbitrary nonempty leaf subsets force old T.
    gclose={}
    for x in pos:
        hx={x}
        for h in gs:hx|={y|h for y in hx}
        gclose[x]=mask(hx)
    tables={x:maketable(x) for x in pos}
    count=Counter()

    def visit(F,forbidden,queue,score):
        count['calls']+=1
        if F&forbidden:return
        assert score<=0,(m,F,score)
        if not queue or score+sum(costs[y] for y in bits(queue))<=0:return
        x=min(bits(queue),key=lambda y:(-costs[y],y))
        xb=1<<x
        q=queue^xb
        visit(F,forbidden|xb,q,score)
        tab=tables[x]
        H=F|gclose[x]
        for k in place:H|=tab[k][(F>>(8*k))&255]
        plus=H^F
        if H&forbidden:return
        cost=score+sum(vals[k][(plus>>(8*k))&255] for k in place)
        visit(H,forbidden,q&~H,cost)

    visit(0,0,pmsk,0)
    points=[]
    for f in (set(witness0),set(witness1)):
        assert uc(f) and all(x|g in f for x in f for g in gs)
        assert sum(costs[x] for x in f)==0
        points.append(sum(uv[x] for x in f)/len(f))
    delta=G/(m+L)
    assert points[0]<-delta<points[1]
    print('leaf m =',m, 'positive rows',len(pos), 'exact search calls',count['calls'],
          'alpha =',Q(1,2)-delta/2)


if __name__=='__main__':
    certificate()
    small_exact(1,Q(3),Q(4,5),(0,1,8,9,15),(0,2,4,6,15))
    small_exact(2,Q(3),Q(5,11),(0,2,8,10,15,16,18,23,24,26,31),
                (*range(8),15,23,31))
    small_exact(3,Q(47,14),Q(17,42),
                (0,1,8,9,15,16,17,23,24,25,31,32,33,39,40,41,47,48,49,55,56,57,63),
                (*range(8),*range(16,24),*range(32,40),*range(48,56),15,31,47,63))
    print('For every m >= 4: alpha = 1/2 - 7/(36m+126); scaled deficit limit 7/36.')
