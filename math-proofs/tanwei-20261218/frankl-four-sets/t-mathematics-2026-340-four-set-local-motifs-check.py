#!/usr/bin/env python3
"""TV #340 exact bounded-local calculations."""
from itertools import combinations, product
from math import ceil, factorial, gcd, comb
from fractions import Fraction as Q
def charge(G,w):
    n=len(G)
    N=1<<len(w)
    c=[sum(a if x>>i&1 else -a for i,a in enumerate(w))
       -sum(int(x&g==g)-int(x&g==0) for g in G) for x in range(N)]
    OR={0:{0}}
    for s in range(1,1<<n):
        j=(s&-s).bit_length()-1
        xs=OR[s^(1<<j)]
        OR[s]=xs|{G[j]|x for x in xs}
    def projections(i,z):
        for s in range(1<<n):
            if s>>i&1: continue
            Qs={z|x for x in OR[s]}
            yield (factorial(s.bit_count())*factorial(n-1-s.bit_count())
                   * sum(max(0,c[y]) for y in Qs))
    nums=[max(sum(projections(i,z)) for z in range(N) if z&g==g)
          for i,g in enumerate(G)]
    return tuple(1+Q(k,factorial(n)) for k in nums)


def ensure_cycle(k):
    G=[(1<<j)|(1<<((j+1)%k))|(1<<(k+j)) for j in range(k)]
    w=(5,)*k+(3,)*k
    d=[sum(g>>i&1 for g in G) for i in range(2*k)]
    p=[]
    for i in range(2*k):
        c=Q(0)
        for e in G:
            if not(e>>i&1):continue
            U=[w[j] for j in range(2*k) if j!=i and e>>j&1]
            c+=min(Q(sum(Y),(1<<a)-1) for a in range(1,len(U)+1)
                   for Y in combinations(U,a))
        p.append(c/w[i])
    theta=min(p)
    rho=max(Q(x,y) for x,y in zip(d,w))
    K=ceil(rho*theta/(theta-1))
    assert (theta,rho,K)==(Q(16,15),Q(2,5),7)
    C=charge(G,tuple(K*z for z in w))
    t=max(ceil(49*r) for r in C)
    print('cycle',k,'scaled weight mass',K*sum(w),'charge',str(C[0]),'heavy',t)
    assert len(set(C))==1
    return t
def common_D():
    blocks=(2,1,1,2,2)
    w=(2,2,2,1,1)
    G=((0,1),(0,2),(1,3),(2,4))
    assert all(sum(blocks[i] for i in e)==3 for e in G)
    cap=[]
    for i in range(5):
        su=Q(0)
        for e in G:
            if i not in e:continue
            vs=[w[j] for j in e if j!=i for _ in range(blocks[j])]
            su+=min(Q(sum(Y),(1<<a)-1) for a in range(1,len(vs)+1)
                    for Y in combinations(vs,a))/blocks[i]
        cap.append(su)
    assert tuple(cap)==w
    W=sum(s*z for s,z in zip(blocks,w))
    D=gcd(W,*(2*x for x in w))
    t=ceil(Q(W*((1<<sum(blocks))-1),D))
    assert t==1530
    # Deterministic replay controls for the relevant "empty-row strictness".
    from random import Random
    rn=Random(340)
    shifts=[];p=0;ws=[]
    for b,z in zip(blocks,w):
        shifts.append(((1<<b)-1)<<p);p+=b;ws+=[z]*b
    GS=tuple(sum(shifts[i] for i in e) for e in G)
    sample=[]
    for k in range(200):
        seed={rn.randrange(1,1<<p) for _ in range(1+k%13)}
        S={0}
        for x in (*seed,*GS):S|={x|z for z in S}
        sample.append({x|z for x in seed for z in S})
    sample += [{x for x in range(1,1<<p)}]
    for B in sample:
        assert B and 0 not in B
        q=lambda x:sum(z for i,z in enumerate(ws) if x>>i&1)
        low=[x for x in B if not any(y!=x and y&x==y for y in B)]
        assert sum(2*q(x)-W for x in B)>=sum(map(q,low))>0
    print('minimal-row strictness controls',len(sample))
    print('interior-double common-leaf threshold',t,'max removals per copy',t-1)
    return t
def counts():
    T=max(770761,*(ensure_cycle(k) for k in (3,4,5)))
    D=8*(T-1)+32
    r=common_D()
    bound=Q(7*D,12)+48+25027+216*(r-1)
    # Internal four-sets of blocks, each at most 255 points.
    inside=Q(comb(254,3),4)
    print('heavy T',T,'new root deletion coefficient',bound,'internal coefficient',inside,
          'all deletions coefficient',bound+inside,'physical width',255)
    assert T==770761
if __name__=='__main__':counts()
