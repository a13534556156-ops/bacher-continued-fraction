#!/usr/bin/env python3
"""TV #439: recognize all-budget integrality, with exact small polytope audit."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import isqrt
from random import Random

def forest_info(n,edges):
    g=[[] for _ in range(n)]
    for a,b in edges: g[a].append(b); g[b].append(a)
    parent=[-2]*n; sg=[1]*n; roots=[]; order=[]
    for r in range(n):
        if parent[r]!=-2: continue
        roots.append(r); parent[r]=-1; start=len(order); order.append(r)
        while start<len(order):
            u=order[start]; start+=1
            for v in g[u]:
                if v==parent[u]: continue
                assert parent[v]==-2
                parent[v]=u; sg[v]=-sg[u]; order.append(v)
    ch=[[v for v in g[u] if parent[v]==u] for u in range(n)]
    return ch,roots,order,sg

def membership(mask,j): return mask>>j&1

def bad_one(n,ch,order,sg,row):
    for mult in (1,-1):
        val=[0]*n; sub=[0]*n
        for u in reversed(order):
            val[u]=mult*sg[u]*membership(row,u)
            sub[u]=1<<u
            for v in ch[u]:
                if val[v]>0:
                    val[u]+=val[v]; sub[u]|=sub[v]
            if val[u]>=2:
                return sub[u], F(1,val[u])
    return None

def inverse(a):
    n=len(a)
    m=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for t in range(n):
        k=next((k for k in range(t,n) if m[k][t]),None)
        if k is None: return None
        m[t],m[k]=m[k],m[t]; d=m[t][t]; m[t]=[z/d for z in m[t]]
        for k in range(n):
            if k==t or not m[k][t]: continue
            d=m[k][t]; m[k]=[u-d*v for u,v in zip(m[k],m[t])]
    return [r[n:] for r in m]

def combine(A,B,q,ts,sign):
    out={}
    for (p,va),ma in A.items():
        for (c,vb),mb in B.items():
            if p and c and p!=c and sign*(ts[c-1]-ts[p-1])<=0: continue
            z=[]
            for i,(aa,bb) in enumerate(zip(va,vb),start=1):
                if aa is None: z.append(bb); continue
                if bb is None: z.append(aa); continue
                if p!=i or c!=i: break
                cc=tuple(a+b for a,b in zip(aa,bb))
                if any(abs(x)>1 for x in cc): break
                z.append(cc)
            if len(z)==q:
                out.setdefault((p,tuple(z)),tuple(a|b for a,b in zip(ma,mb)))
    return out

def obstruction(n,edges,rows):
    # Return block bit masks, their y-values, and rows tight in the witness.
    ch,roots,order,sg=forest_info(n,edges)
    m=len(rows)
    for i,row in enumerate(rows):
        ob=bad_one(n,ch,order,sg,row)
        if ob is not None:
            S,t=ob
            return (S,),(t,),(i,)
    for q in range(2,min(m,n)+1):
        for J in combinations(range(m),q):
            vals=[tuple(sg[v]*membership(rows[i],v) for i in J) for v in range(n)]
            # Enumerating different common denominators may repeat the same tuple.
            for d in range(2,isqrt(q**q)+1):
                for ts in product(range(1,d),repeat=q):
                    tabs=[None]*n
                    for u in reversed(order):
                        tab={(0,(None,)*q):(0,)*q}
                        for ell in range(1,q+1):
                            vec=[None]*q; vec[ell-1]=vals[u]
                            pat=[0]*q; pat[ell-1]=1<<u
                            tab[(ell,tuple(vec))]=tuple(pat)
                        for v in ch[u]:
                            tab=combine(tab,tabs[v],q,ts,sg[u])
                        tabs[u]=tab
                    alltab={(0,(None,)*q):(0,)*q}
                    for root in roots:
                        alltab=combine(alltab,tabs[root],q,ts,0)
                    for (_,cols),blocks in alltab.items():
                        if None in cols: continue
                        mat=list(zip(*cols))
                        if any(sum(t*a for t,a in zip(ts,r))%d for r in mat): continue
                        if inverse(mat) is not None:
                            return blocks,tuple(F(t,d) for t in ts),J
    return None

def coordinates(n,edges,rows,cert):
    blocks,rs,J=cert
    _,_,_,sg=forest_info(n,edges)
    x=[F(0)]*n
    for S,r in zip(blocks,rs):
        for v in range(n):
            if membership(S,v): x[v]=r if sg[v]==1 else 1-r
    B=[sum(x[v] for v in range(n) if membership(row,v)) if i in J else F(row.bit_count()) for i,row in enumerate(rows)]
    assert all(F(b).denominator==1 and b>=0 for b in B)
    assert all(x[u]+x[v]<=1 for u,v in edges)
    # Independent ambient-rank verification: all active equations in x.
    eq=[]
    for i,xi in enumerate(x):
        if xi in (0,1): eq.append(tuple(int(j==i) for j in range(n)))
    for u,v in edges:
        if x[u]+x[v]==1: eq.append(tuple(int(j in (u,v)) for j in range(n)))
    for i,row in enumerate(rows):
        a=tuple(membership(row,j) for j in range(n))
        s=sum(xj*aj for xj,aj in zip(x,a))
        assert s<=B[i]
        if s==B[i]: eq.append(a)
    assert any(inverse(a) is not None for a in combinations(eq,n)) and any(0<xi<1 for xi in x)
    return x,B

def lp_vertex_search(n,edges,rows):
    """Independent exhaustive test: choose n ambient normals and actual RHS values."""
    E=[(tuple(int(i==v) for i in range(n)),(0,1),-1) for v in range(n)]
    E += [(tuple(int(i in (u,v)) for i in range(n)),(1,),-1) for u,v in edges]
    rowvec=[tuple(membership(row,v) for v in range(n)) for row in rows]
    E += [(a,tuple(range(sum(a)+1)),i) for i,a in enumerate(rowvec)]
    for entries in combinations(E,n):
        mat,rights,inds=zip(*entries)
        inv=inverse(mat)
        if inv is None: continue
        for rhs in product(*rights):
            x=[sum(a*r for a,r in zip(row,rhs)) for row in inv]
            if not all(0<=v<=1 for v in x) or all(v.denominator==1 for v in x): continue
            if any(x[u]+x[v]>1 for u,v in edges): continue
            # Marked normals bind by construction. Other budgets can be loose.
            return x
    return None

two=[sum(1<<i for i in row) for row in ((2,3,4),(0,1,4))]
three=[sum(1<<i for i in row) for row in ((0,1,2),(1,2,3,4),(0,1,4))]
path=[(i,i+1) for i in range(4)]
for r in two: assert obstruction(5,path,[r]) is None
for inds in combinations(range(3),2): assert obstruction(5,path,[three[i] for i in inds]) is None
for R in (two,three):
    cert=obstruction(5,path,R)
    assert cert is not None
    x,B=coordinates(5,path,R,cert)
    assert B==[1]*len(R)
    print('P5',len(R),'rows, witness:',list(map(str,x)),list(map(str,B)))
assert coordinates(5,path,three,obstruction(5,path,three))[0]==[F(1,2),0,F(1,2),0,F(1,2)]
tests=[]
for es in ([],[(0,1)],[(0,1),(1,2)]):
    tests.extend((3,es,rows) for rows in combinations_with_replacement(range(8),2))
for es in ([],[(0,1),(1,2)]):
    tests.extend((3,es,rows) for rows in combinations_with_replacement(range(8),3))
rng=Random(439)
for _ in range(42):
    es=[(rng.randrange(i),i) for i in range(1,4) if rng.randrange(3)]
    R=tuple(rng.randrange(16) for _ in range(rng.randint(1,3)))
    tests.append((4,es,R))
bad=0
for n,es,R in tests:
    w=obstruction(n,es,R)
    v=lp_vertex_search(n,es,R)
    assert (w is None)==(v is None),(n,es,R,w,v)
    if w:
        coordinates(n,es,R,w)
        bad+=1
print(f"{len(tests)} ambient LP audits, {bad} explicit nonintegral witnesses")
