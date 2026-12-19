#!/usr/bin/env python3
"""TV #438. Python 3 stdlib, exact arithmetic, no external files."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from random import Random

def digits(z,b):
    result=[]
    while z:
        a=z%b
        result.append(a)
        z=(a-z)//b
    return result

def weight(z,b):
    return sum(digits(z,b))

def value(d,b):
    return sum(x*(-b)**j for j,x in enumerate(d))

def geometry(b,h):
    L=b**h
    m=(L-1)//(b+1)
    return L,m,L-m

def hole_formula(b,h,B):
    L,m,T=geometry(b,h)
    if B==0: return 1
    return weight(1-B if B<=T else L-B,b)

def compact_witness(b,h,B):
    L,m,T=geometry(b,h)
    if B==0: return 0,True,set()
    r=int(B>T)
    a=digits(L-B if r else 1-B,b)
    assert len(a)<=h and value(a,b)==1+r*(L-1)-B
    cut=set()
    # Slots are numbers of nodes at a common level, starting from 0.
    keep={r:(0,0)}
    for j in reversed(range(len(a))):
        if not a[j]: continue
        d=h-j
        s=1 if d%2==0 else 0
        prev,slot=keep[s]
        assert d>prev
        start=slot*b**(d-prev)
        assert a[j]<b
        cut.update((d,start+k) for k in range(a[j]))
        keep={s:(d,start+a[j]),1-s:(d,start)}
    assert len(cut)==sum(a)
    return r,False,cut

def verify_tree(b,h,B,r,extra,cut):
    # Independently reconstruct all phase values and the independent set.
    phase=[r]
    taken=bool(r)
    seen=0
    last=0
    for d in range(1,h+1):
        row=[]
        for i,p in enumerate(phase):
            ps=p if (d-1)%2==0 else 1-p
            for j in range(b):
                idx=b*i+j
                changed=(d,idx) in cut
                s=p^changed
                seen+=changed
                row.append(s)
                cs=s if d%2==0 else 1-s
                assert not (ps and cs)
                taken+=cs
                if d==h: last+=cs
        phase=row
    assert seen==len(cut)
    leaf_phase=r^extra
    leaf=1-leaf_phase
    assert not (r and leaf)
    taken+=leaf
    c=last+leaf
    E=(b**(h+1)-1)//(b-1)
    assert c==B
    D=len(cut)+extra
    assert D==hole_formula(b,h,B)
    assert (b+1)*taken==E+b*c-D
    return taken

def merge(u,v):
    ans=[-1]*(len(u)+len(v)-1)
    for i,p in enumerate(u):
        if p<0: continue
        for j,q in enumerate(v):
            if q>=0 and p+q>ans[i+j]: ans[i+j]=p+q
    return ans

def maxvec(u,v):
    return [max(u[i] if i<len(u) else -1,v[i] if i<len(v) else -1)
            for i in range(max(len(u),len(v)))]

@lru_cache(None)
def subtree(b,h):
    # DP with explicit include/exclude root; -1 denotes impossible leaf count.
    if h==0: return [0],[-1,1]
    no,yes=subtree(b,h-1)
    free=maxvec(no,yes)
    off,on=[0],[1]
    for _ in range(b):
        off=merge(off,free)
        on=merge(on,no)
    return off,on

def brute(b,h):
    n=(b**(h+1)-1)//(b-1)
    es=[((i-1)//b,i) for i in range(1,n)]+[(0,n)]
    leaf_mask=sum(1<<i for i in range(n-b**h,n+1))
    best=[-1]*(b**h+2)
    for I in range(1<<(n+1)):
        if any((I>>u)&(I>>v)&1 for u,v in es): continue
        q=(I&leaf_mask).bit_count()
        best[q]=max(best[q],I.bit_count())
    return best

rng=Random(438)
N_digit=0
for b in range(2,12):
    for z in range(-240,241):
        a=digits(z,b)
        assert value(a,b)==z and all(0<=j<b for j in a)
        for j in range(11):
            assert weight(z+(-b)**j,b)-sum(a) in (1,-b)
            N_digit+=1
N_all=N_wit=N_brute=0
for b,h in [(2,h) for h in (2,4,6,8,10,12)]+[(3,h) for h in (2,4,6)]+[(b,h) for b in (4,5,6,7,8) for h in (2,4)]:
    L,M,T=geometry(b,h)
    E=(b**(h+1)-1)//(b-1)
    no,yes=subtree(b,h)
    dp=maxvec(merge(no,[0,1]),yes)
    if (b,h) in ((2,2),(3,2)):
        assert dp==brute(b,h)
        N_brute+=1
    best=-1
    dist=Counter()
    for B in range(L+1):
        best=max(best,dp[B])
        D=hole_formula(b,h,B)
        assert (b+1)*best==E+b*B-D
        assert (b+1)*dp[B]==E+b*B-D # equality quota also optimal
        if B: dist[D]+=1
        N_all+=1
    top=1+(b-1)*(L-1)//(b+1)
    assert max(dist)==hole_formula(b,h,top)==(b-1)*h
    assert sum(k*v for k,v in dist.items())==((b-1)*h*(L-1))//2
    if h<=4:
        uniform=Counter(map(sum,product(range(b),repeat=h)))
        uniform[(b-1)*h//2]-=1
        uniform[0]+=1
        assert +uniform==dist
    for B in sorted({0,1,L,T,top,max(1,T-1),min(L,T+1),*[rng.randint(1,L) for _ in range(8)]}):
        assert verify_tree(b,h,B,*compact_witness(b,h,B))==dp[B]
        N_wit+=1
    print(f"b={b}, H={h}, n={E+1}, {L} budgets, peak B={top}, exact max gap {Fraction((b-1)*h,b+1)}")
print(f"{N_digit} digit transitions; {N_all} DP quota+budget pairs; {N_wit} constructed trees; {N_brute} full independent-set enumerations")
