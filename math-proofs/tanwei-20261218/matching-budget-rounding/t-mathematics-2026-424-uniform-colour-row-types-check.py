#!/usr/bin/env python3
"""Tanwei #424. Standard-library exact arithmetic; no input files."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
from random import Random

def sums(nl,nr,E,a):
    L=[0]*nl; R=[0]*nr
    for (i,j),b in zip(E,a):
        L[i]+=b; R[j]+=b
    return L,R

def pairing(nl,nr,E,a):
    G=[[] for _ in range(nl+nr)]
    O=[]
    for e,b in enumerate(a):
        if b%2:
            i,j=E[e]
            G[i].append((e,0)); G[nl+j].append((e,1))
            O.append(e)
    M={}
    singles=[]
    for v,V in enumerate(G):
        if len(V)%2:
            assert v>=nl
            singles.append((V[-1][0],v-nl))
        for i in range(0,len(V)-1,2):
            u,w=V[i:i+2]
            M[u]=w; M[w]=u
    seen=set()
    ans=[]
    for start in [e for e,c in singles]+O:
        if start in seen:continue
        e,s=start,1 # enter through right side
        path=[]
        while e not in seen:
            seen.add(e); path.append((e,s))
            h=M.get((e,1-s))
            if h is None:break
            e,s=h
        cyc=M.get((path[-1][0],1-path[-1][1]))==(start,1)
        assert len(path)%2==0 and all(s==1-i%2 for i,(e,s) in enumerate(path))
        ans.append(([e for e,s in path],cyc))
    assert len(seen)==len(O)
    return ans,singles

def find_signs(V,d,norm):
    N=len(V)
    if not N:return []
    h=len(V[0])
    T=[[0]*h]
    for a in V:T.append([x+y for x,y in zip(T[-1],a)])
    for t in range(min(d,N-1)+1):
        for cuts in combinations(range(1,N),t):
            out=[0]*h; i=0; s=1; Z=[]
            for j in (*cuts,N):
                out=[w+s*(b-a) for w,a,b in zip(out,T[i],T[j])]
                Z += [s]*(j-i)
                i=j; s=-s
            if norm(out)<=2*d:return Z
    raise AssertionError("no Hobby-Rice certificate")

def half_round(nl,nr,E,y,H,targets,label,norm,d):
    """y is integral in units 2^-H. Keep every left sum exactly fixed."""
    S=2**H
    x=y[:]
    left,right=sums(nl,nr,E,x)
    assert all(v%S==0 for v in left)
    stats=defaultdict(int)
    for _ in range(H):
        seq,single=pairing(nl,nr,E,x)
        cells=[]
        for ls,cyc in seq:
            assert len(ls)%2==0
            cells+=list(zip(ls[::2],ls[1::2]))
            stats["closed" if cyc else "open"]+=1
        V=[[b-a for a,b in zip(label[e],label[f])] for e,f in cells]
        g=find_signs(V,d,norm)
        move={}
        for (e,f),b in zip(cells,g): move[e]=-b; move[f]=b
        s=0
        for e,v in single:
            dv=right[v]-targets[v]*S
            assert dv%2!=0
            s+= (1 if dv>0 else -1)*move[e]
        if s>0: move={e:-z for e,z in move.items()}
        for e,z in move.items():x[e]+=z
        L,R=sums(nl,nr,E,x)
        assert L==left and all(0<=z<=S and z%2==0 for z in x)
        def radius(Q):return sum(abs(v-S*b) for v,b in zip(Q,targets))
        assert radius(R)<=radius(right)+4*d
        stats["single"]+=len(single)
        x=[a//2 for a in x]; S//=2
        left=[u//2 for u in L]; right=[u//2 for u in R]
    err=[sum((2**H*a-b)*v[i] for a,b,v in zip(x,y,label)) for i in range(len(label[0]))]
    assert norm(err)<=2**H*2*d
    assert sum(abs(a-b) for a,b in zip(right,targets))<=sum(abs(a-2**H*b) for a,b in zip(sums(nl,nr,E,y)[1],targets))/2**H+4*d
    return x,stats

def color_hist(c,p,K):
    h=[0]*K
    for j,i in enumerate(p):h[c[i][j]]+=1
    return h

def test_robust():
    rng=Random(424)
    for a in (0,1):
        stats=defaultdict(int)
        for _ in range(120):
            N=16; H=4
            r=rng.randrange(1,6); k=rng.randrange(2,11)
            typ=[i%r for i in range(N)]
            rows=[[i for i in range(N) if typ[i]==j] for j in range(r)]
            base=[[rng.randrange(k) for j in range(N)] for i in range(r)]
            F0=[[base[typ[i]][j] for j in range(N)] for i in range(N)]
            C=[v[:] for v in F0]
            edits=0
            if a:
                for pos in rng.sample(range(N*N),rng.randrange(N+1)):
                    i,j=divmod(pos,N)
                    C[i][j]=(C[i][j]+rng.randrange(1,k))%k
                    edits+=1
            d=r-1+a
            E=[(j,base[i][j]) for j in range(N) for i in range(r)]
            y=[len(rows[i]) for j in range(N) for i in range(r)]
            target=[sum(row.count(c) for row in C) for c in range(k)]
            tau=[F(t,N) for t in target]
            b=[v//N for v in target]
            rem=N-sum(b)
            for c in sorted(range(k),key=lambda c:-(target[c]%N))[:rem]:b[c]+=1
            rho=sum(abs(s-t) for s,t in zip(tau,b))
            phi=[[F(sum(C[u][j]!=base[i][j] for u in rows[i]),len(rows[i]))
                  for i in range(r)] for j in range(N)]
            tags=[[int(h==i) for h in range(r)]+([phi[j][i]] if a else [])
                  for j in range(N) for i in range(r)]
            norm=lambda x:max(sum(abs(u) for u in x[:r]),abs(x[-1]) if a else 0)
            z,T=half_round(N,k,E,y,H,b,tags,norm,d)
            for key in T: stats[key]+=T[key]
            typ_assign=[i%r for i,w in enumerate(z) if w]
            assert len(typ_assign)==N
            fix=[]
            bad=[]
            for i in range(r):
                js=[j for j,h in enumerate(typ_assign) if h==i]
                fix += js[len(rows[i]):]
                bad += [i]*max(0,len(rows[i])-len(js))
            assert len(fix)==len(bad)<=d
            for j,i in zip(fix,bad):typ_assign[j]=i
            P=[None]*N
            for i in range(r):
                js=[j for j,h in enumerate(typ_assign) if h==i]
                rr=rows[i]
                nr=len(rr)
                assert nr==len(js)
                T=min(range(nr),key=lambda s:sum(C[rr[(v+s)%nr]][j]!=base[i][j] for v,j in enumerate(js)))
                for v,j in enumerate(js):P[j]=rr[(v+T)%nr]
            assert sorted(P)==list(range(N))
            err=sum(abs(u-v) for u,v in zip(color_hist(C,P,k),tau))
            assert err<=(12*d+4*F(edits,N) if a else 6*d)+2*rho
        print("approximate types" if a else "exact types",120,dict(stats))

def circuits(E,g):
    k=1+max(max(e) for e in E)
    D=[[] for _ in range(k)]
    par=list(range(k))
    def root(u):
        while u!=par[u]:u=par[u]
        return u
    chords=[]
    for j,(u,v) in enumerate(E):
        if not 0<g[j]<1:continue
        if root(u)==root(v):chords.append(j)
        else:
            par[root(u)]=root(v)
            D[u].append((v,j,1));D[v].append((u,j,-1))
    ans=[]
    for j in chords:
        u,v=E[j]
        q=deque([(v,[])])
        seen={v}
        while q:
            w,path=q.popleft()
            if w==u:
                ans.append([(j,1)]+path)
                break
            for x,e,s in D[w]:
                if x not in seen:
                    seen.add(x);q.append((x,path+[(e,s)]))
    return ans

def exact_two(aa,bb,g):
    E=list(zip(bb,aa)); g=g[:]
    S=sum(g)
    assert S.denominator==1
    def vector(C):
        out=[0]*len(E)
        for i,s in C:out[i]=s
        return out
    time=0
    while True:
        C=circuits(E,g)
        if not C:
            assert all(v in (0,1) for v in g)
            return g,time
        v=[sum(s for i,s in p) for p in C]
        if 0 in v:d=vector(C[v.index(0)])
        elif len(C)>1:
            d=[v[1]*a-v[0]*b for a,b in zip(vector(C[0]),vector(C[1]))]
        else:
            sgn=1 if v[0]>0 else -1
            C=[(j,s*sgn) for j,s in C[0]]
            down=min(g[j] if s>0 else 1-g[j] for j,s in C)
            for j,s in C:g[j]-=down*s
            assert all(v in (0,1) for v in g)
            need=S-sum(g)
            for j,s in C:
                if need==0:break
                g[j]+=s
                need-=s
            assert need==0 and all(v in (0,1) for v in g)
            return g,time+1
        step=min((1-g[j])/s if s>0 else g[j]/(-s) for j,s in enumerate(d) if s)
        assert step>0
        g=[y+step*s for y,s in zip(g,d)]
        time+=1

def test_two_types():
    rng=Random(624)
    found=cycles=0
    while found<240:
        n=rng.randrange(4,18); k=rng.randrange(2,8); c=rng.randrange(1,n)
        a=[rng.randrange(k) for _ in range(n)]; b=[rng.randrange(k) for _ in range(n)]
        j=set(rng.sample(range(n),c)); l=set(rng.sample(range(n),c))
        if j==l:continue
        g=[F(int(i in j)+int(i in l),2) for i in range(n)]
        tau=[sum(y for h,y in zip(a,g) if h==j)+sum(1-y for h,y in zip(b,g) if h==j) for j in range(k)]
        if any(v.denominator!=1 for v in tau):continue
        z,t=exact_two(a,b,g)
        tt=[sum(y for h,y in zip(a,z) if h==j)+sum(1-y for h,y in zip(b,z) if h==j) for j in range(k)]
        assert sum(z)==sum(g) and sum(abs(u-v) for u,v in zip(tt,tau))<=2
        cycles+=t;found+=1
    # Two equal row types, split red/blue, odd quota: 2 is necessary.
    z,_=exact_two([0,1],[1,0],[F(1,2),F(1,2)])
    p=sum(y for h,y in zip([0,1],z) if h==0)+sum(1-y for h,y in zip([1,0],z) if h==0)
    assert abs(p-1)==1
    print("exact two-type cases:",found,"cycle operations:",cycles)

def hst_uniform():
    checks=0
    for m,t in ((1,1),(1,3),(2,1)):
        r=2*m; n=2*m*m*t; a=m*t; k=2*m*m
        keys={}; mat=[]
        for i in range(n):
            row=[]
            for j in range(n):
                I,J=i//a,j//a
                key=(min(I,J),max(I,J)) if I!=J else (-1,I//2)
                row.append(keys.setdefault(key,len(keys)))
            mat.append(row)
        assert len(keys)==k and len(set(tuple(s) for s in mat))==r
        assert all(sum(s.count(c) for s in mat)==n*t for c in range(k))
        exact=2*n
        for P in __import__("itertools").permutations(range(n)):
            h=color_hist(mat,P,k)
            D=sum(abs(v-t) for v in h)
            assert D>=m
            exact=min(exact,D)
            checks+=1
        assert exact==2*((m+1)//2)
    print("HST genuine-uniform small permutations:",checks)

if __name__=="__main__":
    test_robust()
    test_two_types()
    hst_uniform()
