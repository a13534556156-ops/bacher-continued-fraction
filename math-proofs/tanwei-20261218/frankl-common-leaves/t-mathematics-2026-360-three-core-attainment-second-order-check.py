#!/usr/bin/env python3
"""TV #360: integer equality-face controls and explicit near-minimal three-core extensions."""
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
            if load==capacity:
                assert B==frozenset((7,)) or B in (frozenset((0,x,7)) for x in (1,2,4)) or len(B)==8
                if B==frozenset((7,)): assert len({3,5,6}&S)>=2
                else: assert not S and not D
            min_slack=min(min_slack,capacity-load)
    assert min_slack==0 and count['tight']==29
    assert all(rate(frozenset(range(8)),x)==24 for x in range(7))
    print('Orbit table:',len(reps),'orbits;',len(FS),'labelled fibres;',dict(count))


def small_exact(m,L,G,witness0,witness1):
    n=8*(1<<m)
    gs=[7|(8<<i) for i in range(m)]
    lv=[m-2*(x>>3).bit_count() for x in range(n)]
    uv=[Q(2*(x&7).bit_count()-3,3) for x in range(n)]
    qr=[Q(lv[x])-L*uv[x]-G for x in range(n)]
    d=lcm(*(v.denominator for v in qr))
    costs=[int(v*d) for v in qr]
    assert 0 not in costs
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
    count=Counter(); equal=set()

    def visit(F,forbidden,queue,score):
        count['calls']+=1
        if F&forbidden:return
        assert score<=0,(m,F,score)
        if F and score==0: equal.add(F)
        if not queue or score+sum(costs[y] for y in bits(queue))<0:return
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
    return [frozenset(bits(F)) for F in sorted(equal)],Q(1,2)-delta/2



def small_controls():
    orders=[
    (1,Q(3),Q(4,5),(0,1,8,9,15),(0,2,4,6,15),6),
    (2,Q(3),Q(5,11),(0,2,8,10,15,16,18,23,24,26,31),(*range(8),15,23,31),10),
    (3,Q(47,14),Q(17,42),
     (0,1,8,9,15,16,17,23,24,25,31,32,33,39,40,41,47,48,49,55,56,57,63),
     (*range(8),*range(16,24),*range(32,40),*range(48,56),15,31,47,63),6)]
    for m,L,G,W0,W1,hits in orders:
        F,p=small_exact(m,L,G,W0,W1)
        assert len(F)==hits
        for b in F:
            sources=[a for a in F if all(x|y in b for x,y in product(a,b))]
            assert sources==[b]
            assert max(Q(sum(x>>i&1 for x in b),len(b)) for i in range(3+m))>p
        print('m =',m, ':',len(F),'tight tests; every possible top accepts only itself.')

def tight_A(m,a):
    return {x|(z<<3) for x in (0,1<<a,7) for z in range(1<<m)}

def tight_B(m,y):
    return {x|(z<<3) for x in range(8) for z in range(1<<m) if x==7 or (z>>y&1)==0}

def build(m,k,check_all=False):
    U=1<<m
    roots=[7|8<<j for j in range(m)]
    bottom={0}|{7|z<<3 for z in range(U)}
    top=set(range(8*U))
    fs=[(tight_A(m,a),(m+7)*k+1) for a in range(3)]
    fs += [(tight_B(m,j),2*k) for j in range(m)]
    assert set.intersection(*(f for f,r in fs))==bottom
    upper=1  # spare tag bit; no chosen tag can be the empty external trace.
    tags={}
    for family,copies in fs:
        assert copies>=0 and uc(family)
        assert all(x|y in family for x in bottom for y in family)
        width=copies.bit_length()
        for i in range(1,copies+1):
            t=i<<upper
            assert t not in tags
            tags[t]=family
        upper+=width
    W=(1<<upper)-1
    size=m+3
    F={x|((W^t)<<size) for t,a in tags.items() for x in a}
    F|=bottom
    F|={x|(W<<size) for x in top}
    N=9*U*(2*m+7)*k+18*U+1
    assert len(F)==N and set(roots)<=F
    q=Q(1,2)-Q(7,36*m+126)
    c= (7*U-Q(28,9)-m)/(2*m+7)
    assert all(Q(sum(x>>i&1 for x in F),N)==q+c/N for i in range(size))
    if check_all: assert uc(F)
    return N,upper,q,c

if __name__=='__main__':
    certificate()
    small_controls()
    for m,k in ((4,1),(4,2),(5,2),(6,3)):
        n,b,q,c=build(m,k,m==4 and k==1)
        print('exact extensions',m,k,n,'rows;',b,'outside labels; alpha=',q,'second-order numerator=',c)
