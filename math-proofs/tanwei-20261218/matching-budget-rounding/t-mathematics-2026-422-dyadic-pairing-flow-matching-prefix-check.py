#!/usr/bin/env python3
"""#422: exact small-instance replay of dyadic half-edge pairing.
The Hobby–Rice witness is found by finite sign-pattern search, no external packages.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from random import Random
from math import isqrt

def degrees(n, edges, a, directed=False):
    out = [0]*n
    for (u,v),z in zip(edges,a):
        out[u]+=z
        out[v]+= -z if directed else z
    return out

def trails(n, edges, a, closed_only):
    inc = [[] for _ in range(n)]
    odd = [e for e,z in enumerate(a) if z%2]
    mate = {}
    for e in odd:
        for s,v in enumerate(edges[e]): inc[v].append((e,s))
    for q in inc:
        if closed_only: assert not len(q)%2
        for j in range(0,len(q)-1,2):
            p,r=q[j:j+2]
            mate[p]=r
            mate[r]=p
    starts = [(e,s) for e in odd for s in (0,1) if (e,s) not in mate]
    starts += [(e,0) for e in odd]
    waiting = set(odd)
    ans = []
    for ee,ss in starts:
        e,s=ee,ss
        if e not in waiting: continue
        L=[]
        while e in waiting:
            waiting.remove(e)
            L.append((e,s))
            h=mate.get((e,1-s))
            if h is None: break
            e,s=h
        cyclic=mate.get((L[-1][0],1-L[-1][1]))==(ee,ss)
        if closed_only: assert cyclic
        ans.append((L,cyclic))
    assert not waiting
    return ans

def signs(word, dim, norm):
    # One of these words must satisfy the displayed inequality by Hobby–Rice.
    if not word: return []
    k=len(word)
    P=[[0]*dim]
    for v in word: P.append([x+y for x,y in zip(P[-1],v)])
    for r in range(min(dim,k-1)+1):
        for cut in combinations(range(1,k),r):
            t=0
            w=[0]*dim
            for j,s in enumerate((*cut,k)):
                for h in range(dim):
                    w[h]+=(-1)**j*(P[s][h]-P[t][h])
                t=s
            if norm(w)<=dim:
                ends=(0,*cut,k)
                return [(-1)**j for j in range(r+1) for _ in range(ends[j],ends[j+1])]
    raise AssertionError("no sign witness")

def rounding(n, E, x, H, norm, labels, *, directed, c=None):
    """Input x integers in 2^-H units; bounds x∈[0,1] for physical arcs."""
    L=len(E)
    dim=len(labels[0])
    assert all(norm(h)<=1 for h in labels)
    aux=[]
    if directed:
        for v in range(n):
            aux += [(v,n),(n,v)]
    EE=E+aux
    h=labels+[[0]*dim for _ in aux]
    # Optional exact primary cost for a flow: track gross auxiliary flow separately.
    extended=directed and c is not None
    if extended:
        hh=[q+[int(i>=L)] for i,q in enumerate(h)]
        nn=lambda z: max(norm(z[:-1]),abs(z[-1]))
    else:
        hh,nn=h,norm
    if not directed and c is not None: assert all(z>=0 for z in c)
    dim=len(hh[0])
    a=x[:]+[0]*len(aux)
    scale=2**H
    initial_degrees=degrees(n+1 if directed else n,EE,a,directed)
    if directed:
        assert all(v%scale==0 for v in initial_degrees)
    # We test capacities one or two (matching or b-matching), infer minimum integer caps.
    else: caps=[(v+scale-1)//scale for v in initial_degrees]
    T=defaultdict(int)
    for j in range(H,0,-1):
        order=trails(n+1 if directed else n,EE,a,directed)
        data=[]
        for ls,closed in order:
            if not directed and closed: assert len(ls)%2==0
            data.append(([(e, ((1-2*s) if directed else (-1)**i)) for i,(e,s) in enumerate(ls)],closed))
            T["cycles" if closed else "paths"]+=1
        W=[(e,s) for ls,_ in data for e,s in ls]
        S=signs([[s*y for y in hh[e]] for e,s in W],dim,nn)
        d={e:s*t for (e,s),t in zip(W,S)}
        lab = [sum(d[e]*hh[e][i] for e in d) for i in range(dim)]
        assert nn(lab)<=dim
        P=[]
        for ls,closed in data:
            EEls=[e for e,s in ls]
            P+=list(zip(EEls,EEls[1:]))
            if closed: P.append((EEls[-1],EEls[0]))
        if c is not None:
            criterion=sum(c[e]*d[e] for e in d if e<L)
        elif directed:
            criterion=sum(d[e] for e in d if e>=L)
        else:
            criterion=sum((d[e]+d[f])//2 for e,f in P if d[e]==d[f])
        if criterion>0: d={e:-u for e,u in d.items()}
        before=a[:]
        for e,u in d.items(): a[e]+=u
        if directed:
            b=degrees(n+1,EE,a,True)
            repairs=0
            for v in range(n):
                diff=b[v]-initial_degrees[v]
                repairs+=abs(diff)
                if diff>0: a[L+2*v+1]+=diff
                else: a[L+2*v]+=-diff
            assert repairs<=4*dim
            assert degrees(n+1,EE,a,True)==initial_degrees
            assert sum(a[L:])-sum(before[L:]) <= (5 if extended else 4)*dim
            T["repair_flow"]+=repairs
        else:
            edits={e for e,f in P if d[e]==d[f]==1}
            assert len(edits)<=(2 if c is not None else 1)*dim
            for e in edits: a[e]-=2
            assert all(v<=scale*b for v,b in zip(degrees(n,EE,a),caps))
            T["repair_edges"]+=len(edits)
        assert all(0<=v<=scale for v in a[:L]) and all(v>=0 for v in a[L:])
        assert all(v%2==0 for v in a)
        scale//=2
        a=[v//2 for v in a]
        initial_degrees=[v//2 for v in initial_degrees] if directed else initial_degrees
    q=[sum((2**H*a[e]-x[e])*h[e][i] for e in range(L)) for i in range(len(labels[0]))]
    assert norm(q)<=2**H*dim*(1 if directed else (5 if c is not None else 3))
    assert all(a[e]==x[e]//2**H for e in range(L) if x[e] in (0,2**H))
    if directed: assert sum(a[L:])<=dim*(5 if extended else 4)
    if c is not None: assert sum(c[e]*(2**H*a[e]-x[e]) for e in range(L))<=0
    return a[:L],T

def packet_labels(x, orders, t, cardinal):
    m=len(x)
    mu=[min(p,1-p) for p in x]
    labels=[[] for p in x]
    d=0
    blocks=[]
    for pi,ww in orders:
        S=[]
        open_=[]
        mass=0
        for e in pi:
            if not mu[e]: continue
            open_.append(e)
            mass+=mu[e]
            if mass>=t:
                S.append(open_)
                open_=[]
                mass=0
        if open_: S.append(open_)
        blocks.append(S)
        for s in (0,1):
            lo=d
            for v in labels: v += [0]*len(S)
            for i,group in enumerate(S):
                for e in group: labels[e][lo+i]=ww[e] if s==0 else 1-2*int(x[e]>F(1,2))
            d+=len(S)
        assert len(S)<=sum(mu)/t+1
    ranges=[]
    d=0
    for S in blocks:
        for _ in (0,1):
            ranges.append((d,d+len(S)))
            d+=len(S)
    if cardinal:
        for v in labels: v.append(1)
        ranges.append((d,d+1))
    norm=lambda a: max((sum(abs(u) for u in a[l:r]) for l,r in ranges),default=0)
    return labels,norm

def acene(m):
    e=[]
    for r in (0,1):
        e += [(r*(2*m+1)+i,r*(2*m+1)+i+1) for i in range(2*m)]
    e += [(2*i,2*m+1+2*i) for i in range(m+1)]
    P=[2*i for i in range(m)]+[2*m+2*i+1 for i in range(m-1,-1,-1)]
    P += [e for i in range(m) for e in (2*i+1,2*m+2*i)]
    P += list(range(4*m,5*m+1))
    return e,P

def main():
    rng=Random(422)
    L1=lambda a:sum(map(abs,a))
    agg=defaultdict(int)
    for k in range(180):
        n=8
        E=[(i,j) for i in range(4) for j in range(4,8)]
        a=[0]*16
        for _ in range(8):
            j=list(range(4,8))
            rng.shuffle(j)
            for i,r in enumerate(j):
                if rng.randrange(4): a[E.index((i,r))]+=1
            if k%3==0:
                rng.shuffle(j)
                for i,r in enumerate(j):
                    if rng.randrange(3)==0 and a[E.index((i,r))]<8: a[E.index((i,r))]+=1
        H=3
        h=[[0]*3 for _ in E]
        for v in h: v[rng.randrange(3)]=rng.choice((-1,1))
        c=[rng.randrange(9) for _ in E] if k%2 else None
        _,t=rounding(n,E,a,H,L1,h,directed=False,c=c)
        for key in t: agg[key]+=t[key]
    print("180 bipartite b-matching inputs; paths, cycles, actual down-repairs:",
          agg["paths"],agg["cycles"],agg["repair_edges"])
    agg=defaultdict(int)
    for k in range(150):
        n=6
        E=[(i,(i+1)%n) for i in range(n)] + [(0,2),(1,3),(2,5),(5,0)]
        idx={p:i for i,p in enumerate(E)}
        a=[0]*len(E)
        circuits=[list(range(n)),[idx[(0,2)],idx[(2,5)],idx[(5,0)]],
                  [idx[(0,2)],idx[(2,3)],idx[(3,4)],idx[(4,5)],idx[(5,0)]],
                  [idx[(1,3)],idx[(3,4)],idx[(4,5)],idx[(5,0)],idx[(0,1)]]]
        for _ in range(8):
            zz=rng.choice(circuits+[[]])
            for i in zz:a[i]+=1
        # Complement some arcs and reverse orientation: now b need not be zero.
        for i,(u,v) in enumerate(E):
            if (i+k)%3==0:
                E[i]=(v,u)
                a[i]=8-a[i]
        h=[[0]*2 for _ in E]
        for v in h: v[rng.randrange(2)]=rng.choice((-1,1))
        c=[rng.randrange(-5,6) for _ in E] if k%2 else None
        _,t=rounding(n,E,a,3,L1,h,directed=True,c=c)
        for key in t: agg[key]+=t[key]
    print("150 general directed flows, odd cycles and integer b allowed; cycles, actual repair units:",
          agg["cycles"],agg["repair_flow"])
    for m in (8,16,32,100,200):
        E,pi=acene(m)
        H=1+(m+1).bit_length()
        S=2**H
        aa=[S//2+m-i for i in range(m)]
        serial=aa+[0]
        gg=[S]+serial
        a=[z for _ in range(2) for y in aa for z in (y,S-y)]
        a += [gg[i]-gg[i+1] for i in range(m+1)]
        x=[F(v,S) for v in a]
        ww=[1]*len(a)
        t0=sum(min(u,1-u) for u in x)+1  # 1 block per order; exercise the exact rounder
        labels,norm=packet_labels(x,[(pi,ww)],t0,True)
        M,t=rounding(4*m+2,E,a,H,norm,labels,directed=False)
        d=len(labels[0]); assert 2*m+1-sum(M)<=3*d
        vals=[]
        for e in pi: vals.append((vals[-1] if vals else 0)+M[e]-x[e])
        D=max(map(abs,vals))
        assert D<=6*d+2*t0+1
        assert (8*(2*m+1-sum(M))+4)*D>=F(1,5)*m
        print("acene:",m,"missing edges:",2*m+1-sum(M),"full-order error:",float(D))

def prefix_controls():
    rng=Random(42)
    tests=0
    for directed in (False,True):
        for m in (8,12,14,18,31,42):
            E,pi=acene(m)
            H=4
            S=2**H
            # Small off-corner mass: average mainly an initial perfect matching
            # and shift with two other rung choices.
            a0=[S-2 if i<m//2 else 1 for i in range(m)]
            a=[z for _ in range(2) for y in a0 for z in (y,S-y)]
            g=[S]+a0+[0]
            a += [u-v for u,v in zip(g,g[1:])]
            if directed:
                E=[(u,v) if (u%(2*m+1)+u//(2*m+1))%2==0 else (v,u)
                   for u,v in E]
            x=[F(u,S) for u in a]
            mu=sum(min(u,1-u) for u in x)
            other=pi[:]; rng.shuffle(other)
            w=[rng.choice((-1,0,1)) for _ in E]
            orders=[(pi,[1]*len(a)),(other,w)]
            b=max(1,isqrt(int(2*mu)))
            labels,norm=packet_labels(x,orders,b,not directed)
            z,_=rounding(4*m+2,E,a,H,norm,labels,directed=directed)
            dim=len(labels[0])
            for P,ww in orders:
                s=0
                for e in P:
                    s+=ww[e]*(z[e]-x[e])
                    assert abs(s)<=(2 if directed else 6)*dim+2*b+1
            if directed:
                f=degrees(4*m+2,E,z,True)
                g=degrees(4*m+2,E,x,True)
                assert sum(abs(u-v) for u,v in zip(f,g))<=8*dim
            else:
                assert 0<=2*m+1-sum(z)<=3*dim
            tests+=1
    print(tests,"multi-order weighted reflected-mass checks")

def directed_lower():
    count=0
    for m in (1,2,3):
        U,pi=acene(m)
        E=[(u,v) if (u%(2*m+1)+u//(2*m+1))%2==0 else (v,u) for u,v in U]
        aa=[F(7,12)+F(m+1-2*i,4*m*m) for i in range(1,m+1)]
        xx=[w for _ in (0,1) for z in aa for w in (z,1-z)]
        t=[F(1)]+aa+[F(0)]
        xx += [a-b for a,b in zip(t,t[1:])]
        den=12*4*m*m
        x=[int(v*den) for v in xx]
        b=[q//den for q in degrees(4*m+2,E,x,True)]
        for code in range(1<<len(E)):
            z=[(code>>i)&1 for i in range(len(E))]
            g=degrees(4*m+2,E,z,True)
            r=sum(abs(u-v) for u,v in zip(g,b))//2
            s=D=0
            for e in pi:
                s+=den*z[e]-x[e]
                D=max(D,abs(s))
            assert 3*(8*r+4)*D>=m*den
            count+=1
    print(count,"arbitrary 0/1 directed outputs in exact lower tests")

if __name__=="__main__":
    main()
    prefix_controls()
    directed_lower()
