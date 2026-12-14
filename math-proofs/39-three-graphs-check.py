"""Exact, finite cross-checks for the three connected graph candidate.
Run with Python 3.11+; no packages. This is not a formal proof of the limits.
Checks actual edges, integer homomorphism counts via variable elimination,
closed-cone supporting inequalities on finite examples, and DFZ coefficients.
"""
from itertools import combinations, product
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import prod
E=[(int(i),int(j)) for i,j in '02 06 07 13 14 15 16 23 24 27 35 37 46 56'.split()]
B=((3,5,6,9,10),(1,2,7,11,12),(3,3,3,12,12))
assert all(len(b)==5 and sum(i.bit_count() for i in b)==10 for b in B)

def graph(n,edges):
    g=[set() for _ in range(n)]
    for a,b in edges:
        assert 0<=a<n and 0<=b<n and a!=b
        g[a].add(b)
        g[b].add(a)
    return g

def edges(g):
    return [(i,j) for i,S in enumerate(g) for j in sorted(S) if i<j]

def components(g):
    u=set(range(len(g)))
    res=[]
    while u:
        v={min(u)}
        while True:
            w=v | set().union(*(g[x] for x in v))
            if w==v: break
            v=w
        res.append(v)
        u-=v
    return res

H=graph(8,E)
def homsH(G):
    # Direct exhaustive search; no rigidity assumption.
    seq=(1,5,6,3,4,2,7,0)
    xs={}
    def rec(i):
        if i==8:
            yield tuple(xs[j] for j in range(8))
            return
        v=seq[i]
        c=set(range(len(G)))
        for j in H[v]:
            if j in xs: c &= G[xs[j]]
        for a in c:
            xs[v]=a
            yield from rec(i+1)
        xs.pop(v,None)
    return list(rec(0))

def attach(ms):
    out=set(E)
    lab=list(range(8))
    for m in ms:
        f=[]
        for i in range(8):
            if i in range(3,7) and (1<<(i-3))&m:
                f.append(i)
            else:
                f.append(len(lab))
                lab.append(i)
        out.update(tuple(sorted((f[i],f[j]))) for i,j in E)
    g=graph(len(lab),out)
    assert all(lab[j] in H[lab[i]] for i,j in edges(g))
    assert len(components(g))==1
    return g,lab

def join(parts):
    # A fresh universal vertex, carrying label 8.
    lab=[]; out=[]
    for G,L in parts:
        t=len(lab)
        out.extend((t+i,t+j) for i,j in edges(G))
        lab.extend(L)
    n=len(lab)
    out.extend((i,n) for i in range(n))
    return graph(n+1,out),lab+[8]

def remove_last(g):
    return [S-{len(g)-1} for S in g[:-1]]

HC=(H,list(range(8)))
C0=B[0]*4+B[1]
C1=tuple((Counter(B[0]*4+B[1]*2)-Counter(B[2])).elements())
assert Counter(C1)+Counter(B[2])==Counter(B[0]*4+B[1]*2)
assert all(len(c)==25 and sum(i.bit_count() for i in c)==50 for c in [C0,C1])
T0=attach(C0); T1=attach(C1); TM=attach(B[0])
small=[HC,T0,T1,TM]
large=[join([HC]*4+[T0]),join([HC]*4+[T1]),join([TM]*5)]
def shape():
    assert homsH(H)==[tuple(range(8))] and all(len(S)<7 for S in H)
    assert [len(g) for g,l in small]==[8,158,158,38]
    assert [sum({l[x],l[y]}=={5,6} for x,y in edges(g)) for g,l in [T0,T1]]==[25,26]
    for j,(g,l) in enumerate(large):
        assert len(g)==191 and len(components(g))==1
        assert [i for i,r in enumerate(g) if len(r)==190]==[190]
        assert sorted(map(len,components(remove_last(g))))==([8,8,8,8,158] if j<2 else [38]*5)
    print('small (#vertices,#edges)',[(len(g),len(edges(g))) for g,l in small])
    print('large (#vertices,#edges)',[(len(g),len(edges(g))) for g,l in large])

def blow(rows):
    # Label domains, not prescribed for the independent direct homsH search.
    sets=[(i,) for i in range(8)]
    sets[1]=tuple(rows)
    for i in range(4): sets[i+3]=tuple(sorted({r[i] for r in rows}))
    L=[]; vals=[]
    for i,s in enumerate(sets):
        vals.extend(s); L.extend([i]*len(s))
    def ok(i,j):
        a,b=L[i],L[j]
        if b not in H[a]: return False
        if a==1: return vals[i][b-3]==vals[j]
        if b==1: return vals[j][a-3]==vals[i]
        return True
    G=graph(len(L),[(i,j) for i,j in combinations(range(len(L)),2) if ok(i,j)])
    assert [tuple(L[x] for x in t) for t in homsH(G)]==[tuple(range(8))]*len(rows)
    return G,L

def eliminate(src,tgt,restricted=True):
    # Generic exact partition sum: one Boolean factor per edge.
    # Eliminate a vertex by summing its local factor over the domain.
    # In projected hosts the domain restrictions follow from the rigid core.
    g,l=src; G,L=tgt
    domains=[tuple(j for j in range(len(G)) if not restricted or L[j]==r) for r in l]
    adj=[S.copy() for S in g]
    factors=[]
    for i,j in edges(g):
        factors.append(((i,j),{(a,b):1 for a in domains[i] for b in domains[j] if a in G[b]}))
    un=set(range(len(g)))
    while un:
        x=min(un,key=lambda v:(prod(len(domains[u]) for u in adj[v]),len(adj[v]),-v))
        un.remove(x)
        vs=tuple(sorted(adj[x]))
        for a in vs:
            adj[a] |= adj[x]
            adj[a] -= {a,x}
        pick=[f for f in factors if x in f[0]]
        factors=[f for f in factors if x not in f[0]]
        vxs=vs+(x,)
        ops=[(tuple(vxs.index(u) for u in I),d) for I,d in pick]
        cache=defaultdict(int)
        for w in product(*(domains[a] for a in vxs)):
            tot=1
            for idx,dd in ops:
                tot*=dd.get(tuple(w[u] for u in idx),0)
                if not tot: break
            if tot: cache[w[:-1]]+=tot
        factors.append((vs,cache))
    return prod(d.get((),0) for v,d in factors)

def local(G):
    # Independent count using marginal fibre sizes, not the graph edges of D or M.
    rows=[t[3:7] for t in homsH(G)]
    assert rows
    freq={m:Counter(tuple(r[i] for i in range(4) if m>>i&1) for r in rows) for m in range(1,16)}
    def f(m,r):
        return freq[m][tuple(r[i] for i in range(4) if m>>i&1)]
    def star(masks):
        return sum(prod(f(m,r) for m in masks) for r in rows)
    return len(rows),star(C0),star(C1),star(B[0])

def lift(t):
    n,u,v,m=t
    return n**4*u,n**4*v,m**5

def dfz_test(v,s,js=(1,2,3,4)):
    # a*(Ym-Y0) <= sigma*Ym/5 + c*(Y1-Ym).
    # Multiply by 5, then exponentiate and clear denominators.
    u,w,m=v
    assert 0<m<=s**191
    for j in js:
        t=2**j
        a=2*t-1
        c=(j-1)*t+1
        v1=u**(5*a)*w**(5*c)
        assert m**(5*(a+c)-1) <= v1
        assert m**(5*(a+c)+1) <= v1*s**191

def checks():
    shape()
    hrows=[[(0,0,0,0)],[(0,0,0,0),(1,0,1,0)],[(0,0,0,0),(1,0,1,0),(0,1,1,1)],
           [(0,1,0,1),(1,0,1,0),(0,0,1,1),(0,0,1,0)]]
    lifts=[]
    for rows in hrows:
        host=blow(rows)
        raw=local(host[0])
        rr=lift(raw)
        apex=join([host])
        assert all(not homsH(graph(len(N),[(a,b) for a,b in combinations(range(len(N)),2) if sorted(N)[a] in apex[0][sorted(N)[b]]]))
                   for N in apex[0][:-1])
        assert tuple(eliminate(g,host) for g in small)==raw
        assert tuple(eliminate(g,apex) for g in large)==rr
        dfz_test(rr,len(apex[0]))
        lifts.append((rr,len(apex[0])))
        print('table host',len(rows),'H,T0,T1,TM =',raw,'apex-host hom=',rr)
    u=lifts[1][0]
    assert u[0]==u[2] and u[1]==2*u[2]
    for n in (4,5):
        G=graph(n,combinations(range(n),2))
        x=local(G)
        assert tuple(eliminate(g,(G,None),False) for g in small)==x
        print('K'+str(n),': H, T0,T1,TM checked by unrestricted elimination. N=',x[0])
        rr=tuple((n+1)*c for c in lift(x))
        dfz_test(rr,n+1)
        lifts.append((rr,n+1))
    count=0
    for k in (1,2,3):
        for X in combinations(lifts,k):
            v=[sum(u[i] for u,_ in X) for i in range(3)]
            dfz_test(v,sum(s for _,s in X),(1,2))
            count+=1
    print('DFZ: tested both count and density on',count,'single or disjoint-union hosts')
    for j in range(1,64):
        t=2**j
        assert (2*t-1)-F((j-1)*t+1,8*j)>=t
    for q,m,r in [(3,3,2),(83,81,20)]:
        # Support formulas only, not an enumeration of the huge table.
        w=q**(2*r-1)
        n=w*m*r*(q-1)
        h={1:w,2:w,3:w*m*(q-1),5:w*m,6:w*m,9:w*m,10:w*m,7:n,11:n,12:m*r*w//q}
        b0,b1,b2=[prod(h[t] for t in b) for b in B]
        assert F(b1,b0)==F((q-1)*r**3,q*m*m)
        assert F(b2*b0,b1*b1)==F(m,r)**4
        u,v,y=[F(n**30,prod(h[t] for t in b)) for b in [C0,C1,B[0]*5]]
        assert all(i.denominator==1 for i in [u,v,y])
        assert y/u==F(b1,b0) and v/y==F(m,r)**4
    # Extreme upsets for the order constraints beta_S <= beta_U when S subset U.
    # It suffices to check 0/1 beta for any linear bound (threshold integration).
    masks=sorted(set(C0+C1))
    ct=0
    for f in product((0,1),repeat=len(masks)):
        be=dict(zip(masks,f))
        if any(be[i]>be[t] for i in masks for t in masks if i&t==i): continue
        ct+=1
        b0,b1,b2=[sum(be[m] for m in b) for b in B]
        assert b1-b0<=3 and 2*b1-b0-b2<=4
    print('Boolean upper sets on ten masks:',ct)
    print('OK')

if __name__=='__main__':
    checks()

