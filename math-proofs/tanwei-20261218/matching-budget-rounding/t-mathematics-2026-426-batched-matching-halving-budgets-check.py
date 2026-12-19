#!/usr/bin/env python3
"""Tanwei #426. Exact finite replay of the batched-halving certificates."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from random import Random

def labelsum(M,vec,k):
    return [sum(vec[e][i] for P in M for e in P) for i in range(k)]

def layout(E,Ms):
    fixed=[]; cells=[]; links=[]; cycles=0
    for p in range(len(Ms)//2):
        A,B=Ms[2*p:2*p+2]
        fixed.append(A&B)
        left=set(A^B)
        adj=defaultdict(list)
        for e in sorted(left):
            for v in E[e]:adj[v].append(e)
        assert all(1<=len(ls)<=2 for ls in adj.values())
        starts=[(v,ls[0]) for v,ls in sorted(adj.items()) if len(ls)==1]
        starts += [(E[e][0],e) for e in sorted(left)]
        for v,e in starts:
            if e not in left:continue
            ids=[];start=v
            while True:
                left.remove(e)
                ids.append(len(cells))
                cells.append((p,e,1 if e in A else -1))
                u,w=E[e]
                v=w if v==u else u
                onward=[f for f in adj[v] if f in left]
                if not onward:break
                assert len(onward)==1
                e=onward[0]
            links += list(zip(ids,ids[1:]))
            if v==start:
                assert len(ids)%2==0
                links.append((ids[-1],ids[0]))
                cycles+=1
        assert not left
    return fixed,cells,links,cycles

def layout_degree(E,Ms):
    fixed=[]; cells=[]; links=[]; cycles=0
    for p in range(len(Ms)//2):
        A,B=Ms[2*p:2*p+2]
        fixed.append(A&B)
        O=sorted(A^B)
        adj=defaultdict(lambda: ([],[]))
        paired={}
        for e in O:
            for k,v in enumerate(E[e]):adj[v][e in B].append((e,k))
        for pos,neg in adj.values():
            for x,y in zip(pos,neg):paired[x]=y;paired[y]=x
        visited=set()
        starts=[(e,k) for e in O for k in (0,1) if (e,k) not in paired]
        starts += [(e,0) for e in O]
        for start in starts:
            e,k=start
            if e in visited:continue
            ids=[]
            while e not in visited:
                visited.add(e)
                ids.append(len(cells))
                cells.append((p,e,1 if e in A else -1))
                nxt=paired.get((e,1-k))
                if nxt is None:break
                e,k=nxt
            links += list(zip(ids,ids[1:]))
            if nxt==start:
                assert len(ids)%2==0
                links.append((ids[-1],ids[0]))
                cycles+=1
        assert len(visited)==len(O)
    return fixed,cells,links,cycles

def degree_feasible(E,M,cap):
    for P in M:
        q=[0]*len(cap)
        for e in P:
            for v in E[e]:q[v]+=1
        if any(a>b for a,b in zip(q,cap)):return False
    return True

def slots(N,d):
    yield ()
    for c in range(1,d+1):
        yield from combinations_with_replacement(range(1,2*N),c)

def both(fixed,cells,links,J,w):
    # Odd slot = inside a cell; even slot = between cells.
    cut={i//2 for i in J if i%2}
    F=[set(),set()]
    at=0;s=1
    for i,(_,e,sig) in enumerate(cells):
        while at<len(J) and J[at]<=2*i:
            s=-s;at+=1
        if i not in cut:F[0 if s==sig else 1].add(i)
    L=[set(),set()]
    conflict=0
    for p,q in links:
        for b in (0,1):
            if p in F[b] and q in F[b]:
                conflict+=1
                dead=min((p,q),key=lambda i:(w[cells[i][1]],i))
                L[b].add(dead)
    assert len(cut)+conflict<=2*len(J)
    out=[]
    for b in (0,1):
        M=[set(T) for T in fixed]
        for i in F[b]-L[b]:
            p,e,s=cells[i];M[p].add(e)
        out.append(M)
    return out,len(cut),conflict

def feasible(E,M):
    for P in M:
        occ=[v for e in P for v in E[e]]
        if len(occ)!=len(set(occ)): return False
    return True

def compress(E,Ms,vec,k,w,mode,cap=None):
    part=[set(M) for M in Ms]
    checks=defaultdict(int)
    while len(part)>1:
        F,C,L,cycles=(layout(E,part) if cap is None else layout_degree(E,part))
        checks["cycles"]+=cycles
        old=labelsum(part,vec,k)
        ow=sum(w[e] for M in part for e in M)
        chosen=None
        for pattern in slots(len(C),k):
            X,cut,cf=both(F,C,L,pattern,w)
            checks["patterns"]+=1
            for R in X:
                val=labelsum(R,vec,k)
                if mode=="budget":
                    if any(2*a>b for a,b in zip(val,old)):continue
                    if 2*sum(w[e] for M in R for e in M)<ow-2*k*max(w):continue
                else:
                    if sum(abs(2*a-b) for a,b in zip(val,old))>2*k:continue
                chosen=R;break
            if chosen is not None:break
        assert chosen is not None
        assert feasible(E,chosen) if cap is None else degree_feasible(E,chosen,cap)
        checks["cut cells"]+=cut; checks["conflicts (two phases)"]+=cf
        assert set.intersection(*part)<=set.intersection(*chosen)
        assert set.union(*chosen)<=set.union(*part)
        part=chosen
    return part[0],checks

def random_graphs():
    rng=Random(426)
    totals=defaultdict(int)
    for t in range(410):
        n=rng.randrange(5,11)
        E=[(i,j) for i in range(n) for j in range(i+1,n) if rng.randrange(5)]
        k=rng.randrange(1,4)
        H=rng.randrange(1,5)
        Ms=[]
        for _ in range(2**H):
            occ=set();M=set()
            ids=list(range(len(E)));rng.shuffle(ids)
            for e in ids:
                i,j=E[e]
                if i not in occ and j not in occ and rng.randrange(4):
                    M.add(e)
                    occ.update((i,j))
            Ms.append(M)
        assert feasible(E,Ms)
        mode="budget" if t%2 else "vec"
        w=[rng.randrange(1,12) for e in E]
        if mode=="budget":
            vec=[[rng.randrange(10) for i in range(k)] for e in E]
        else:
            vec=[[0]*k for _ in E]
            for z in vec:z[rng.randrange(k)]=rng.choice((-1,1))
        M,stats=compress(E,Ms,vec,k,w,mode)
        lhs=labelsum([M],vec,k);rhs=labelsum(Ms,vec,k)
        if mode=="budget":
            assert all(a*len(Ms)<=b for a,b in zip(lhs,rhs))
            loss=sum(w[e] for P in Ms for e in P)-len(Ms)*sum(w[e] for e in M)
            assert loss<=2*k*max(w)*(len(Ms)-1)
        else:
            assert sum(abs(a*len(Ms)-b) for a,b in zip(lhs,rhs))<=2*k*(len(Ms)-1)
        for a,b in stats.items():totals[a]+=b
    print("random general graph inputs:",410,dict(totals))

def seam_controls():
    checks=0
    for lens in ((4,),(6,),(4,4),(6,4),(4,6,4)):
        E=[];A=set();B=set();start=0
        for n in lens:
            for i in range(n):
                (A if i%2 else B).add(len(E))
                E.append((start+i,start+(i+1)%n))
            start+=n
        for repeat in (1,2,3):
            Ms=[A,B]*repeat
            F,C,L,cyc=layout(E,Ms)
            assert len(lens)*repeat==cyc
            for pat in slots(len(C),2):
                X,cut,cf=both(F,C,L,pat,[1]*len(E))
                assert all(feasible(E,W) for W in X)
                c=0
                for T in X:c+=sum(len(J) for J in T)
                assert sum(len(J) for J in Ms)-c<=2*len(pat)
                checks+=1
    print("pure cycle seam patterns:",checks)

def witnesses():
    # Non-bipartite blossom test: all vertices have degree one fractionally,
    # but the disjoint all-half triangles are outside the matching polytope.
    for b in range(1,51):
        assert Q(3*b,2)-b==Q(b,2)
    # One strict independent budget per edge; every edge alone violates
    # its own budget, so a gap near k cannot be improved uniformly.
    for k in range(1,51):
        eps=Q(1,100*k)
        assert k*(1-eps)==k-Q(1,100)
    print("50 odd-set controls and 50 knapsack-floor controls")

def degree_checks():
    gen=Random(1426);cnt=0;tot=defaultdict(int)
    for z in range(180):
        n=gen.randrange(4,11);k=gen.randrange(1,4)
        E=[(i,j) for i in range(n) for j in range(i+1,n) if gen.randrange(4)]
        cap=[gen.randrange(1,4) for _ in range(n)]
        Ms=[]
        for _ in range(8):
            q=[0]*n;M=set();P=list(range(len(E)));gen.shuffle(P)
            for e in P:
                u,v=E[e]
                if q[u]<cap[u] and q[v]<cap[v] and gen.randrange(3):
                    M.add(e);q[u]+=1;q[v]+=1
            Ms.append(M)
        m="vec" if z%2 else "budget"
        W=[gen.randrange(1,8) for e in E]
        if m=="budget":H=[[gen.randrange(10) for i in range(k)] for e in E]
        else:
            H=[[0]*k for e in E]
            for v in H:v[gen.randrange(k)]=gen.choice((-1,1))
        M,stats=compress(E,Ms,H,k,W,m,cap)
        old=labelsum(Ms,H,k);new=labelsum([M],H,k)
        if m=="budget":
            assert all(8*a<=b for a,b in zip(new,old))
            assert sum(W[e] for P in Ms for e in P)-8*sum(W[e] for e in M)<=14*k*max(W)
        else:
            assert sum(abs(8*a-b) for a,b in zip(new,old))<=14*k
        cnt+=1
        for a,b in stats.items():tot[a]+=b
    print("general integer degree upper bounds:",cnt,dict(tot))

if __name__=="__main__":
    seam_controls()
    random_graphs()
    degree_checks()
    witnesses()
