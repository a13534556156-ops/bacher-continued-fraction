#!/usr/bin/env python3
"""TV #346: stdlib constructive reconstruction from a pair-degree table."""
from itertools import combinations,permutations
from collections import Counter
from random import Random
D={4:(7,11),6:(7,11,52),8:(7,11,52,224)}
def pairs(e):return combinations(sorted(e),2)
def pairtable(G):return Counter(p for e in G for p in pairs(e))
def true_groups(ss,n):
    j=0; out=[]
    for s in ss:
        out.append((tuple(range(j,j+s)),
                    tuple(frozenset(j+i for i in range(s) if e>>i&1) for e in D[s])))
        j+=s
    return out+[ ((x,),()) for x in range(j,n)]
def emit(groups,n):
    old=set();E=set()
    for C,roots in groups:
        old.update(C)
        for R in roots:
            E.update(R|{x} for x in range(n) if x not in old)
    return E
def recognize(B,H):
    k=len(B)
    if k not in D:return None
    S={e for e in pairs(B) if e[1] in H[e[0]]}
    R=tuple(frozenset(t) for t in combinations(B,3)
            if all(e in S for e in pairs(t)))
    if len(R)!=len(D[k]) or {e for t in R for e in pairs(t)}!=S:return None
    canon=set(D[k])
    for p in permutations(B):
        ix={x:j for j,x in enumerate(p)}
        if {sum(1<<ix[x] for x in e) for e in R}==canon:return R
    return None
def reconstruct(n,d):
    a=[0]*n
    for (u,v),c in d.items():
        if c==2:a[u]+=1;a[v]+=1
    r=[2*min(x,n-1-x) for x in a]
    L=[n-x for x in r]
    H=[set() for _ in range(n)]
    for (u,v),c in d.items():
        if 2*c>4+max(L[u],L[v]):H[u].add(v);H[v].add(u)
    seen=set(); E=[]; junk=[]
    for u in range(n):
        if u in seen:continue
        todo=[u];seen.add(u);B=[]
        while todo:
            v=todo.pop();B.append(v)
            for w in H[v]:
                if w not in seen:seen.add(w);todo.append(w)
        B=tuple(sorted(B))
        RR=recognize(B,H)
        if RR is None:junk.extend(B)
        else:E.append((B,RR))
    from fractions import Fraction
    E.sort(key=lambda x:(Fraction(sum(r[v] for v in x[0]),len(x[0])),x[0]))
    for k in range(0,len(junk),4):
        b=tuple(junk[k:k+4])
        T=tuple(frozenset(b[i] for i in range(4) if t>>i&1) for t in D[4]) if len(b)==4 else ()
        E.append((b,T))
    return E,L,H
def test(case):
    sizes=(8,6,4,8,4,6,4,8,6,4)
    n=sum(sizes)+2; O=true_groups(sizes,n); M=emit(O,n)
    G=set(M)
    rng=Random(346+case)
    if case==1:
        G={e for e in G if not all(v in e for v in (0,1))}
    if case==2:
        y0,y1=2,10
        P=[v for v in range(n) if v not in (y0,y1)]
        G.update(frozenset((y0,y1,*e)) for e in list(combinations(P,2))[:4*n])
    if case==3:
        for _ in range(3*n):
            x=frozenset(rng.sample(range(n),4))
            if rng.randrange(2):
                G.discard(rng.choice(sorted(M,key=lambda s:tuple(sorted(s)))))
            else:G.add(x)
    H,L,HS=reconstruct(n,pairtable(G))
    E=emit(H,n)
    s=[x for B,_ in H for x in B]
    assert sorted(s)==list(range(n))
    foot=sum(abs(i-v) for i,v in enumerate(s))
    perm={v:i for i,v in enumerate(s)}
    kend=sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
    assert kend<=foot
    assert len(E^G)<=30*n
    if case==0:
        assert len(E^G)<=2*n
        for B,R in O:
            if n-max(B)-1>26: assert any(C==B and set(RR)==set(R) for C,RR in H)
    print(case,n,'input edit',len(G^M),'output edit',len(E^G),'foot',foot,'inv',kend)
if __name__=='__main__':
    for j in range(4):test(j)
