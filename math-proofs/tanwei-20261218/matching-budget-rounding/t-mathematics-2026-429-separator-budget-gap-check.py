#!/usr/bin/env python3
"""Tanwei #429 author replay; Python 3 standard library, no data files."""
from itertools import combinations, product
from fractions import Fraction as F
from collections import Counter
from math import log2, sqrt
from random import Random

def gauss(rows,n):
    A=[list(map(F,v)) for v in rows]
    for j in range(n):
        k=next((i for i in range(j,n) if A[i][j]),None)
        if k is None:return
        A[j],A[k]=A[k],A[j]
        p=A[j][j]
        A[j]=[v/p for v in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                p=A[i][j]; A[i]=[u-p*v for u,v in zip(A[i],A[j])]
    return [v[-1] for v in A]

def allowed_supports(t,extra):
    by=[]
    for jj in t:
        by.append([tuple(J) for h in range(1,min(len(jj),1+extra)+1)
                   for J in combinations(range(len(jj)),h)])
    def rec(i,q,S):
        if i==len(t):
            yield S.copy()
            return
        for J in by[i]:
            if len(J)-1<=q:
                yield from rec(i+1,q-len(J)+1,S+[J])
    yield from rec(0,extra,[])

def dot(S,v):return sum(v[e] for e in S)

def opt(columns,rows,bounds,eqrows,eqrhs,w,stats):
    m=len(rows); all_rows=rows+eqrows; rhs=bounds+eqrhs
    vals=[[[dot(S,v) for v in all_rows+[w]] for S in col] for col in columns]
    best=None
    for supp in allowed_supports(columns,len(all_rows)):
        base=[sum(vals[i][S[0]][j] for i,S in enumerate(supp)) for j in range(len(all_rows)+1)]
        diff=[(i,a,[v-u for u,v in zip(vals[i][S[0]],vals[i][a])])
              for i,S in enumerate(supp) for a in S[1:]]
        s=len(diff)
        for rr in combinations(range(len(all_rows)),s):
            p=gauss([[v[j] for _,_,v in diff]+[rhs[j]-base[j]] for j in rr],s)
            if p is None or any(v<=0 for v in p):continue
            result=[{S[0]:F(1)} for S in supp]
            for (i,a,_),v in zip(diff,p):
                result[i][a]=v
                result[i][supp[i][0]]-=v
            if any(min(t.values())<=0 for t in result):continue
            z=[base[j]+sum(v[j]*a for (_,_,v),a in zip(diff,p)) for j in range(len(all_rows)+1)]
            if any(z[j]>rhs[j] for j in range(m)) or z[m:-1]!=rhs[m:]:continue
            stats['feasible_coefficient_vertices']+=1
            if best is None or best[0]<z[-1]:
                best=z[-1],result
    assert best is not None,(columns,bounds,eqrhs)
    return best

def comps(V,edges):
    W=set(V)
    ans=[]
    while W:
        p=min(W); W.remove(p)
        chain=[p]
        for a in chain:
            for e,f in edges:
                b=f if e==a else e if f==a else None
                if b in W:W.remove(b);chain.append(b)
        ans.append(frozenset(chain))
    return ans

def sep(V,edges):
    for k in range(len(V)+1):
        for S in combinations(sorted(V),k):
            T=set(S)
            cc=comps(V-T,edges)
            if all(3*len(C)<=2*len(V) for C in cc):return T,cc

def freeze(V,E,X,rows,b,eq,target,w,xw,stats):
    N=len(V); q=len(rows)+len(eq); fixed=set(); D=0
    blocks=[V]; cols=[X]; initial_target=target.copy(); init_b=b.copy()
    nodes=[]
    while blocks:
        value,xx=opt(cols,rows,b,eq,target,w,stats)
        assert value+dot(fixed,w)>=xw-D*max(w)
        active=[]
        for C,cs,ls in zip(blocks,cols,xx):
            if len(ls)==1:
                i=next(iter(ls))
                assert ls[i]==1
                S=cs[i]
                fixed|=S
                b=[z-dot(S,v) for z,v in zip(b,rows)]
                target=[z-dot(S,v) for z,v in zip(target,eq)]
            else:active.append((C,cs,ls))
        assert len(active)<=q
        if not active:break
        j=max(range(len(active)),key=lambda j:len(active[j][0]))
        C,cs,ls=active.pop(j)
        S,parts=sep(C,E)
        # Only the selected block's separator contribution changes equalities.
        target=[z-sum(c*dot(cs[i]&S,v) for i,c in ls.items()) for z,v in zip(target,eq)]
        D+=len(S);nodes.append(len(C));stats['refinements']+=1
        blocks=[v[0] for v in active]+parts
        cols=[v[1] for v in active]+[list(dict.fromkeys(frozenset(C&Y) for Y in cs)) for C in parts]
    assert all(not({u,v}<=fixed) for u,v in E)
    assert all(dot(fixed,v)<=z for z,v in zip(init_b,rows))
    assert all(abs(dot(fixed,v)-z)<=D for z,v in zip(initial_target,eq))
    assert dot(fixed,w)>=xw-D*max(w)
    for j in range(N.bit_length()+1):
        u=F(N,2**j)
        k=sum(u/2<c<=u for c in nodes)
        assert k<=2*min(q,2*N/u)

def small_lp():
    rng=Random(429);stats=Counter()
    for trial in range(140):
        n=rng.randrange(4,11)
        V=frozenset(range(n))
        E=[(i,rng.randrange(i)) for i in range(1,n)]
        if trial%3==0:
            E += [(i,i+1) for i in range(n-1) if rng.randrange(3)==0]
        X=[]
        for _ in range(2+trial%2):
            order=list(V);rng.shuffle(order)
            S=set()
            for u in order:
                if rng.randrange(4) and all(not ((a==u and b in S) or (b==u and a in S)) for a,b in E):
                    S.add(u)
            X.append(frozenset(S))
        a=[[rng.randrange(4) for _ in V] for _ in range(1+trial%2)]
        Q=[[rng.randrange(-1,2) for _ in V] for _ in range(trial%3==0)]
        w=[rng.randrange(1,6) for _ in V]
        xval=lambda v: F(sum(dot(S,v) for S in X),len(X))
        freeze(V,E,X,a,list(map(xval,a)),Q,list(map(xval,Q)),w,xval(w),stats)
    return stats

def grid(L):
    rot={}; arcs=set()
    delta=[(-1,0),(0,1),(1,0),(0,-1)]
    vid=lambda i,j:i*L+j
    for i,j in product(range(L),repeat=2):
        c=vid(i,j)
        h=1 if i%2==0 else 3
        v=2 if j%2==0 else 0
        exits={h,v}
        for flag in [0,1]:
            rr=[]
            for d,(di,dj) in enumerate(delta):
                pi,pj=i+di,j+dj
                if (d in exits)==(flag==0):
                    if 0<=pi<L and 0<=pj<L:
                        b=vid(pi,pj)
                        rr.append(2*b+1-flag)
                        if flag==0:arcs.add((c,b))
                elif 2*c+1-flag not in rr:
                    rr.append(2*c+1-flag)
            rot[2*c+flag]=rr
            assert len(rr)<=3
    inside_faces={}
    for i,j in product(range(L-1),repeat=2):
        if (i+j)%2!=1:continue
        cyc=[vid(i,j),vid(i,j+1),vid(i+1,j+1),vid(i+1,j)]
        if (cyc[0],cyc[1]) not in arcs:cyc.reverse()
        z=list(zip(cyc,cyc[1:]+cyc[:1]))
        assert all(a in arcs and a not in inside_faces for a in z)
        for a in z:inside_faces[a]=z
    darts={(u,v) for u,lst in rot.items() for v in lst}
    assert all((v,u) in darts for u,v in darts)
    edges=len(darts)//2
    faces=0
    while darts:
        uv=min(darts); faces+=1
        while uv in darts:
            darts.remove(uv)
            u,v=uv; z=rot[v]
            uv=(v,z[(z.index(u)+1)%len(z)])
    assert 2*L*L-edges+faces==2
    return arcs,inside_faces

def cert_grid():
    rng=Random(4292);total=0;Euler=0;charge_counts=0
    for L in [4,8,16,32,64,96]:
        n=L*L
        arcs,ff=grid(L);Euler+=1
        choices=[]
        for a,b in arcs:
            ax,ay=divmod(a,L);bx,by=divmod(b,L)
            if all(0<z<L-1 for z in (ax,ay,bx,by)):
                assert (a,b) in ff
                choices.append((a,b))
        groups=[{i for i in range(n) if f(i//L,i%L)} for f in
                [lambda i,j:i<L//2,lambda i,j:j<L//2,
                 lambda i,j:(i+j)%2==0,lambda i,j:i+j<L,
                 lambda i,j:(i-L//2)**2+(j-L//2)**2<L*L//5,
                 lambda i,j:i%3==0]]
        groups += [set(rng.sample(range(n),rng.randrange(n//4,3*n//4+1))) for _ in range(14)]
        for S in groups:
            if not n//4<=len(S)<=3*n//4:continue
            dig=Counter()
            outside={b for a,b in arcs if a in S and b not in S}
            for x,y in choices:
                if (x in S)==(y in S):continue
                e=next((a,b) for a,b in ff[x,y] if a in S and b not in S) if x not in S else (x,y)
                dig[e]+=1
            assert max(dig.values(),default=0)<=4 and sum(dig.values())<=8*len(outside)
            if L>=64:
                assert 128*len(outside)>=L
            charge_counts+=sum(dig.values())
            total+=1
    n=16; L=4; arcs,ff=grid(L)
    R=[1<<v for v in range(n)]
    for i,j in arcs:R[i]|=1<<j
    sums={}
    B=n//2
    for S in range(1<<n):
        s=S.bit_count()
        u=0
        for i in range(n):
            if (S>>i)&1:u|=R[i]
        eligible=n-u.bit_count()
        feasible_b=max(0,min(eligible,n+B-2*s))
        if 2*s<=n+B:
            assert 4*s+3*feasible_b<=3*n+B
            sums[s]=max(sums.get(s,0),4*s+3*feasible_b)
    return total,Euler,charge_counts,3*n+B-max(sums.values())

def min_tree_cut(hmax):
    old=[[0, 10**5], [10**5, 0]]
    trace=[]
    for h in range(2,hmax+1):
        asz=2**(h-1)-1
        new=[[10**5]*(2*asz+2) for _ in [0,1]]
        for r in [0,1]:
            q=[min(a+r,b+1-r) for a,b in zip(*old)]
            for i,a in enumerate(q):
                for j in range(i,len(q)):
                    k=i+j+r
                    z=a+q[j]
                    if z<new[r][k]:new[r][k]=z
        old=new
        n=2**h-1
        b=sum(2**j for j in range(0,h,2))
        f=[min(a,b) for a,b in zip(*old)]
        assert len(f)==n+1 and f==list(reversed(f))
        assert f[0]==f[-1]==0 and min(f[1:-1])>=1
        trace.append((h,f[b]))
    return trace

def cert_bits():
    r=Random(4293);cases=0
    jump=lambda z: z.bit_count() if z<0 else (z^(z>>1)).bit_count()
    for h in range(64,280,3):
        B=sum(1<<i for i in range(0,h,2))
        K=(16*h-1).bit_length()
        assert h-K-1>=h/2
        for j in range(35):
            z=B+r.randrange(-(h//8),h//8+1)
            assert z>>K==B>>K and jump(z)>=h-K-1
            x=0
            inc=[(-1)**r.randrange(2)*(1<<r.randrange(h+1)) for j in range(r.randrange(1,h//16+2))]
            if sum(inc)<0:inc=[-a for a in inc]
            for i,a in enumerate(sorted(inc,reverse=True),1):
                y=x+a
                assert y>=0 and jump(y)<=jump(x)+2 and jump(y)<=2*i
                x=y
            cases+=1
    return cases

if __name__=='__main__':
    print("small exact column LP:",dict(small_lp()))
    print("grid instances / Euler rotations / arc charges / L=4 LP-opt gap times 4:",cert_grid())
    print("tree levels and exact min boundary on alternating-digit cardinality:",min_tree_cut(12))
    print("signed-bit/carry audits:",cert_bits())
