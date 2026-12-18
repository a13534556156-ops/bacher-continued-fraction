#!/usr/bin/env python3
"""TV #342: exact birth-model overlap identities, stdlib."""
from itertools import combinations
from math import comb
from functools import reduce
from operator import and_
from collections import Counter
def t(a,r):return comb(a,r) if a>=r else 0
def model(schedule,unused=0):
    m=len(schedule)
    groups=sorted(set(schedule))
    E={}
    acts={}
    P={}
    group_of={}
    active=[]
    G=set()
    n=0
    for g in schedule:
        k=acts.get(g,0)
        packet=tuple(range(n,n+(4 if k==0 else 2)))
        n+=len(packet)
        for i in packet:
            group_of[i]=g
            for h,S in active:
                if h!=g:G.add(S|1<<i)
        if k==0:
            a,b,c,d=packet
            rr=(1<<a|1<<b|1<<c,1<<a|1<<b|1<<d)
            E[g]=list(rr)
            P[g]=c
        else:
            f,h=packet
            rr=(1<<P[g]|1<<f|1<<h,)
            P[g]=h
            E[g].append(rr[0])
        for S in rr:active.append((g,S))
        acts[g]=k+1
    for i in range(n,n+unused):
        group_of[i]=-1
        for h,S in active:G.add(S|1<<i)
    return G,E,group_of
def checkpoints(schedule,unused):
    G,E,group=model(schedule,unused)
    roots=[x for RR in E.values() for x in RR]
    counts=[Counter(),Counter(),Counter(),Counter()]
    for e in G:
        bits=[i for i in group if e>>i&1]
        for r in (2,3):
            for p in combinations(bits,r):
                counts[r][sum(1<<i for i in p)]+=1
    x0,x1,x2=(0,0,0)
    C=[]
    for i,j in combinations(group,2):
        if group[i]!=group[j]:
            C.append(counts[2][1<<i|1<<j])
    assert set(C)<={1,2} and C.count(1)==C.count(2)
    for r in (2,3,4):
        T=sum(t(d,r) for d in counts[3].values())
        J=sum(t(d,r) for d in counts[2].values())-3*T
        X=sum(t(counts[3][R],r) for R in roots)
        Y=sum(t(2*k,r)-2*t(k,r) for k in (counts[3][rr[0]] for rr in E.values()))
        U=sum(t(k,r) for k in C)
        assert J==Y+U-3*(T-X)
        if len(G)<=35:
            obs=Counter(reduce(and_,p).bit_count() for p in combinations(G,r))
            assert obs[3]==T and obs[2]==J
        print(schedule,unused,'r',r,'edges',len(G),'exact 2,3',J,T,'first-pair term',Y)
if __name__=='__main__':
    for u,x in [((0,1,2),0),((0,1,0,1),0),((0,0,1,0),0),((0,1,0,1,0,1),1),
                ((0,0,0,1,1,2,3),2),((0,0,0,1,1,1,2,2,2),0)]:
        checkpoints(u,x)
