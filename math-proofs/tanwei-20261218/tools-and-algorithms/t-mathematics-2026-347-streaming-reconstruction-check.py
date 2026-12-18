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

from math import isqrt
from fractions import Fraction
def streaming(n,stream):
    # stream() returns a fresh iterator; no copy of the edge list inside algorithm.
    dv=[0]*n
    for e in stream():
        for v in e:dv[v]+=1
    h=8+isqrt(n)+(isqrt(n)**2<n)
    w2=[max(2*h,2*d-n) for d in dv]
    cap=[max(1,(24*d+b-1)//b) for d,b in zip(dv,w2)]
    F=[{} for _ in range(n)]
    for e in stream():
        for u in e:
            C=F[u]
            for v in e:
                if v==u:continue
                if v in C:C[v]+=1
                elif len(C)<cap[u]:C[v]=1
                else:
                    for x in list(C):
                        C[x]-=1
                        if not C[x]:del C[x]
    tbl={(min(u,v),max(u,v)):0 for u,C in enumerate(F) for v in C}
    num=len(tbl)
    for e in stream():
        for p in pairs(e):
            if p in tbl:tbl[p]+=1
    K={p:d for p,d in tbl.items() if d>h}
    a=[3*d-(n-1) for d in dv]
    for (u,v),d in K.items():
        a[u]-=d-1;a[v]-=d-1
    a=[min(n-1,max(0,x)) for x in a]
    r=[2*min(x,n-1-x) for x in a]
    L=[n-x for x in r]
    H=[set() for _ in range(n)]
    for (u,v),c in K.items():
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
    E.sort(key=lambda x:(Fraction(sum(r[v] for v in x[0]),len(x[0])),x[0]))
    for k in range(0,len(junk),4):
        b=tuple(junk[k:k+4])
        T=tuple(frozenset(b[i] for i in range(4) if t>>i&1) for t in D[4]) if len(b)==4 else ()
        E.append((b,T))
    return E,K,(h,sum(cap),num)
def test(repeat,case):
    sizes=(8,6,4,8,4,6,4,8,6,4)*repeat
    n=sum(sizes)+2; O=true_groups(sizes,n)
    M=emit(O,n)
    G=set(M)
    rng=Random(347+n+case)
    if case==1:G={e for e in G if not {0,1}<=e}
    if case==2:
        Y=[v for v in range(n) if v not in (2,10)]
        G.update(frozenset((2,10,*e)) for e in list(combinations(Y,2))[:4*n])
    GG=list(G);rng.shuffle(GG)
    B,K,stats=streaming(n,lambda:iter(GG))
    out=emit(B,n)
    true=pairtable(M)
    shade={e for C,R in O for t in R for e in pairs(t)}
    missed=sum(true[e] for e in shade if e not in K)
    assert len(out^G)<30*n
    print('n',n,'case',case,'input err',len(G^M),'output err',len(out^G),
          'h/cap/candidates',stats,'kept high',len(K),'missed local mass',missed)
if __name__=='__main__':
    for n,c in [(1,0),(2,0),(2,1),(2,2),(5,0),(10,0)]:test(n,c)
