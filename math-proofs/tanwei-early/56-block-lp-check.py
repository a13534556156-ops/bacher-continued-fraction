"""Small independent exact LP checks for note 56. Signature: 探微 (AI research).
Python 3.10+ with scipy.optimize.linprog; no file or network access.
Direct LP optimality is certified with rational primal and dual witnesses.
The compressed LP is also solved numerically for cross-checks only.
"""
from itertools import combinations,permutations,product
from fractions import Fraction as Q
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from collections import Counter

def graph(n,edges):
    g=[set() for _ in range(n)]
    for i,j in edges:g[i].add(j);g[j].add(i)
    return g

def representatives(n):
    pairs=list(combinations(range(n),2))
    maps=[[pairs.index(tuple(sorted((p[i],p[j])))) for i,j in pairs]
          for p in permutations(range(n))]
    done=set()
    for mask in range(1<<len(pairs)):
        if mask in done:continue
        ids=[i for i in range(len(pairs)) if (mask>>i)&1]
        done.update(sum(1<<s[i] for i in ids) for s in maps)
        yield graph(n,[pairs[i] for i in ids])

def components(g,U):
    left=set(U)
    num=0
    while left:
        num+=1;q=[left.pop()]
        while q:
            extra=g[q.pop()]&left
            q.extend(extra)
            left-=extra
    return num

def maps_on(F,C,H):
    order=list(C)
    partial={}
    def dfs(j):
        if j==len(order):
            yield tuple(partial[i] for i in order)
            return
        i=order[j]
        choices=set(range(len(H)))
        for v in F[i]:
            if v in partial:choices &= H[partial[v]]
        for u in sorted(choices):
            partial[i]=u
            yield from dfs(j+1)
            del partial[i]
    yield from dfs(0)

def subsets(n):
    return [set(A) for k in range(1,n+1) for A in combinations(range(n),k)]

def cliques(F):
    return [tuple(sorted(A)) for A in subsets(len(F))
            if all(A-{i}<=F[i] for i in A) and
               not any(A<=F[j] for j in range(len(F)) if j not in A)]

def block(F,C):
    return sum(len(B)-1 for B in C)==len(F)-components(F,range(len(F)))

def basis_rebuild(xx,rows):
    supp=[i for i,x in enumerate(xx) if x>1e-9]
    basis={}
    for a,b in rows:
        if len(basis)==len(supp):break
        if abs(sum(a[i]*xx[i] for i in supp)-b)>1e-7:continue
        row=[Q(a[i]) for i in supp]+[Q(b)]
        for j in range(len(supp)):
            if not row[j]:continue
            if j in basis:
                row=[v-row[j]*w for v,w in zip(row,basis[j])]
            else:
                basis[j]=[v/row[j] for v in row]
                break
    assert len(basis)==len(supp)
    x=[Q(0)]*len(xx)
    for j in reversed(range(len(supp))):
        x[supp[j]]=basis[j][-1]-sum(x[supp[i]]*basis[j][i] for i in range(j+1,len(supp)))
    assert all(t>=0 for t in x)
    for a,b in rows:assert sum(a[i]*x[i] for i in supp)<=b
    return x

def lp(A,b,c):
    sol=linprog([-z for z in c],A,b,bounds=(0,None),method="highs-ds")
    assert sol.success
    p=basis_rebuild(sol.x,list(zip(A,b)))
    dual=[([-v for v in col],-goal) for col,goal in zip(zip(*A),c)]
    d=basis_rebuild(-sol.ineqlin.marginals,dual)
    v=sum(x*w for x,w in zip(p,c))
    assert v==sum(x*w for x,w in zip(d,b))
    return v,p,d

def direct(F,H,C):
    n,m=len(H),len(F)
    U=subsets(n)
    profiles={}
    for f in maps_on(F,range(m),H):
        a=tuple(f.count(v) for v in range(n))
        cc=[];rr=[]
        for T in U:
            Y={i for i in range(m) if f[i] in T}
            t=components(F,Y)
            r=len(Y)-t
            assert r==sum(max(0,len(set(B)&Y)-1) for B in C)
            rr.append(r);cc.append(t)
        profiles[a,tuple(cc),tuple(rr)]=f
    if not profiles:return None
    k=len(profiles)
    A=[list(col) for col in zip(*(a+r for a,_,r in profiles))]
    v,p,d=lp(A,[1]*n+[len(T)-1 for T in U],[1]*k)
    assert 0<sum(t>0 for t in p)<=2*n-1
    A2=[[-v for v in col]+[1] for col in zip(*(cc for _,cc,_ in profiles))]
    # scale by <=1: objective nonnegative, can always saturate
    q,s,z=lp(A2+[[1]*k+[0]],[0]*len(U)+[1],[0]*k+[1])
    assert q>=0 and sum(t>0 for t in s[:-1])<=2*n-1
    if q:assert sum(s[:-1])==1
    return v,q,profiles,p,d,s,z

def compact(F,H,C,count):
    n,m=len(H),len(F)
    labels={};eq=[];ineq=[]
    def var(k):
        return labels.setdefault(k,len(labels))
    def row(pairs,b,equality=False):
        out=Counter()
        for idx,w in pairs:out[idx]+=w
        (eq if equality else ineq).append((out,b))
    scale=var("scale")
    obj=var("eta") if count else scale
    roots=range(n)
    if count:row([(scale,1)],1,True)
    for i in range(m):
        row([(var(("a",i,v)),1) for v in roots]+[(scale,-1)],0,True)
    for v in roots:
        if not count:row([(var(("a",i,v)),1) for i in range(m)],1)
    labels_v=[[] for _ in roots]
    z=[[] for _ in roots]
    for B in C:
        maps=list(maps_on(F,B,H))
        for j,i in enumerate(B):
            for v in roots:
                row([(var(("w",B,f)),1) for f in maps if f[j]==v]+
                    [(var(("a",i,v)),-1)],0,True)
        for f in maps:
            w=var(("w",B,f))
            for v in f:z[v].append((w,1))
            for v in set(f):labels_v[v].append(w)
            for r in roots:
                row([(var(("r",r,w,v)),1) for v in set(f)]+[(w,-1)],0)
    for r in roots:
        for v in roots:
            terms=z[v]+[(var(("r",r,w,v)),-1) for w in labels_v[v]]
            if count:
                terms += [(var(("a",i,v)),-1) for i in range(m)]
                if r==v:terms.append((obj,1))
            row(terms,0 if count or r==v else 1)
    def mat(src):
        ii=[];jj=[];xx=[]
        for i,(co,b) in enumerate(src):
            for j,val in co.items():ii.append(i);jj.append(j);xx.append(val)
        return csr_matrix((xx,(ii,jj)),shape=(len(src),len(labels))),[b for co,b in src]
    cost=[0]*len(labels);cost[obj]=-1
    sol=linprog(cost,*mat(ineq),*mat(eq),bounds=(0,None),method="highs")
    assert sol.success
    return -sol.fun

def sample():
    for n in (2,3,4):
        for F in representatives(n):
            if all(F) and block(F,cliques(F)):yield F
    for e in [[(0,1),(1,2),(2,3),(3,4)],[(0,1),(1,2),(2,0),(2,3),(2,4),(4,3)],
              [(0,1),(1,2),(2,0),(2,3),(3,4)],[(0,1),(1,2),(0,2),(3,4)]]:
        yield graph(5,e)

def edges(H):
    return [(i,j) for i,S in enumerate(H) for j in sorted(S) if j>i]

def run():
    targets=[H for n in range(2,6) for H in representatives(n) if all(H)]
    hosts=[T for n in range(1,5) for T in representatives(n)]
    def counts(G):
        return [sum(1 for _ in maps_on(G,range(len(G)),T)) for T in hosts]
    hcounts=list(map(counts,targets))
    out=Counter()
    for F in sample():
        C=cliques(F)
        assert block(F,C)
        fc=counts(F)
        for H,hc in zip(targets,hcounts):
            sol=direct(F,H,C)
            if not sol:
                out["no-map"]+=1;continue
            v,q,profiles,p,d,s,z=sol
            assert abs(float(v)-compact(F,H,C,False))<1e-7
            assert abs(float(q)-compact(F,H,C,True))<1e-7
            out["direct+compact-pairs"]+=1
            if q==0:out["zero-count-exp"]+=1
            for T,a,b in zip(hosts,fc,hc):
                # t(F)^numerator(v) >= t(H)^denominator(v)
                n=len(T)
                aa,bb=v.numerator,v.denominator
                assert a**aa*n**(bb*len(H))>=b**bb*n**(aa*len(F))
                out["density-tests"]+=1
                if q:
                    assert a**q.denominator>=b**q.numerator
                    out["count-tests"]+=1
    print("F, H, hosts",len(list(sample())),len(targets),len(hosts),dict(out))
if __name__=="__main__":run()
