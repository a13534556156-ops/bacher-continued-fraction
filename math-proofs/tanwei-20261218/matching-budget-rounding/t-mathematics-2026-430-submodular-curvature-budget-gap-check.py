#!/usr/bin/env python3
"""Tanwei #430 exact author replay, Python standard library only."""
from itertools import combinations, product
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from random import Random
from collections import Counter

def upper_hull(pairs,K):
    by={}
    for c,v,T in pairs:
        if c not in by or by[c][0]<v:by[c]=(v,T)
    opt=None
    for a,(u,A) in by.items():
        if a>K:continue
        if opt is None or opt[0]<u:opt=u,((A,F(1)),)
        for b,(v,C) in by.items():
            if not a<K<b:continue
            lam=F(K-a,b-a)
            y=(1-lam)*u+lam*v
            if opt[0]<y:opt=y,((A,1-lam),(C,lam))
    return opt

def ecov(a,k,b,h):
    p,r,q=F(a,b),F(k-a,b),F(b-k,b)
    u=p/(1-h*r)
    def f(i,j):
        x,y=F(i,a),F(j,b)
        return u*x+y-h*u*x*y
    pairs=[(i+j,f(i,j),(i,j)) for i in range(a+1) for j in range(b+1)]
    exact_exp,special=upper_hull(pairs,k)
    exact_hard=max(v for c,v,_ in pairs if c<=k)
    lam=F(k-a,b-a)
    assert exact_exp==(1-lam)*u+lam
    assert exact_hard==p+r
    assert 1-exact_hard/exact_exp==h*p*q*r/(p*q+r-h*r*r)
    assert 1-(f(a,b)-f(a-1,b))/f(1,0)==h
    assert 1-(f(a,b)-f(a,b-1))/f(0,1)==h*u
    return len(pairs)

def row_replay():
    N=vals=0
    for a in range(1,6):
        for k in range(a+1,10):
            for b in range(k+1,14):
                for h in [F(0),F(1,20),F(1,4),F(1,2),F(3,4),F(9,10),F(1)]:
                    vals+=ecov(a,k,b,h);N+=1
    return N,vals

def rsample(n,r):
    out=[]
    for j in range(r.randrange(n,2*n+1)):
        T=r.sample(range(n),r.randrange(1,min(n,5)+1))
        k=r.randrange(1,len(T)+1)
        A=sum(1<<i for i in T)
        w=r.randrange(1,6)
        out.append((A,k,w))
    return out

def ftable(n,features):
    return [sum(w*min(k,(s&A).bit_count()) for A,k,w in features) for s in range(1<<n)]

def modular_subpick(C,baseline,f,c,budget):
    arr=[];w=baseline
    for i in range(len(c)):
        z=1<<i
        if C&z and not w&z:
            score=f[w|z]-f[w]
            arr.append((score,c[i],z))
            w|=z
    arr.sort(key=lambda q:q[0]/F(q[1]) if q[1] else float('inf'),reverse=True)
    ans=baseline
    for v,cost,z in arr:
        if cost<=budget:
            budget-=cost;ans|=z
        else:
            break
    return ans

def two_candidates_small():
    r=Random(430)
    counts=Counter()
    for j in range(400):
        n=r.randrange(4,10)
        fs=rsample(n,r)
        f=ftable(n,fs)
        c=[1]*n if j%2 else [r.randrange(0,5) for _ in range(n)]
        K=r.randrange(1,max(2,sum(c)))
        C=[sum(c[i] for i in range(n) if s>>i&1) for s in range(1<<n)]
        val,Dstr=upper_hull(((C[s],f[s],s) for s in range(1<<n)),K)
        integ=max(f[s] for s in range(1<<n) if C[s]<=K)
        if len(Dstr)==1:assert val==integ
        else:
            (A,l),(B,m)=Dstr
            J=A&B
            if J:counts['common_support_pairs']+=1
            g=[f[J|s]-f[J] for s in range(1<<n)]
            cc=K-C[J]
            A^=J;B^=J
            def curv(a):
                full=(1<<n)-1
                return max([F(1)-F(a[full]-a[full^(1<<i)],a[1<<i])
                            for i in range(n) if a[1<<i]] or [F(0)])
            h=curv(f)
            assert curv(g)<=h
            p=F(C[A],C[B]);r_=F(cc-C[A],C[B]);q=1-p-r_
            fac=1-h*p*q*r_/(p*q+r_-h*r_*r_)
            S1=modular_subpick(B,0,g,c,cc)
            S2=modular_subpick(B,A,g,c,cc-C[A])
            assert C[S1|J]<=K and C[S2|J]<=K
            W=0 if j%2 else max(f[1<<i] for i in range(n))
            assert max(f[S1|J],f[S2|J])>=f[J]+fac*(val-f[J])-W
            counts['straddling_pairs']+=1
        counts['all_support_LPs']+=1
    return counts

def components(V,E):
    V=set(V)
    out=[]
    while V:
        root=V.pop()
        P=[root]
        for u in P:
            for a,b in E:
                q=b if a==u else a if b==u else -1
                if q in V:V.remove(q);P.append(q)
        out.append(set(P))
    return out

def exact_sep(V,E):
    for z in range(len(V)+1):
        for ss in combinations(sorted(V),z):
            C=set(ss);part=components(V-C,E)
            if all(3*len(P)<=2*len(V) for P in part):return C,part

def bit(S):return sum(1<<u for u in S)

def partition_opt(columns,c,f,K):
    # With a single budget, a vertex uses one column per block except for
    # a possible single two-column block. Enumerate exactly on these small inputs.
    best=None
    for Z in product(*columns):
        cc=sum(c[s] for s in Z)
        v=sum(f[s] for s in Z)
        if cc>K:continue
        S=[((s,F(1)),) for s in Z]
        if best is None or best[0]<v:best=v,S
        for i,T in enumerate(columns):
            for z in T:
                cb=cc-c[Z[i]]+c[z]
                if not cc<K<cb:continue
                q=F(K-cc,cb-cc)
                u=v+q*(f[z]-f[Z[i]])
                if best[0]<u:
                    SS=S.copy();SS[i]=((Z[i],1-q),(z,q));best=u,SS
    assert best is not None
    return best

def check_soft():
    r=Random(430430); totals=Counter()
    for case in range(120):
        n=r.randrange(5,10)
        H={(a,r.randrange(a)) for a in range(1,n)}
        G={e for e in H if r.randrange(2)}
        cc=[r.randrange(1,5) for _ in range(n)]
        F0=rsample(n,r)
        f=ftable(n,F0)
        # Half the time restrict all objective interactions to H via weighted coverage.
        if case%2:
            F0=[((1<<a)|(1<<b),1,r.randrange(1,6)) for a,b in H]+[(1<<a,1,1) for a in range(n)]
            f=ftable(n,F0)
        feasible=[z for z in range(1<<n) if all(not ((z>>a&1) and (z>>b&1)) for a,b in G)]
        X=tuple(sorted(set(r.sample(feasible,r.randrange(2,5)))))
        c=[sum(cc[u] for u in range(n) if z>>u&1) for z in range(1<<n)]
        K=F(sum(c[z] for z in X),len(X))
        E0=F(sum(f[z] for z in X),len(X))
        W=max(f[1<<u] for u in range(n))
        blocks=[set(range(n))];cols=[X]
        frozen=[];spent=0;lost=0
        while blocks:
            val,S=partition_opt(cols,c,f,K-spent)
            assert val+sum(f[z] for z in frozen)>=E0-W*lost
            active=[]
            for B,X,S0 in zip(blocks,cols,S):
                if len(S0)==1:
                    z,prob=S0[0];assert prob==1
                    frozen.append(z);spent+=c[z]
                else:active.append((B,X,S0))
            if not active:break
            assert len(active)==1
            B,X,S0=active[0]
            T,P=exact_sep(B,H)
            lost+=len(T)
            blocks=P
            cols=[tuple(sorted({bit(Q)&z for z in X})) for Q in P]
            totals['exact_separator_steps']+=1
        z=0
        for q in frozen:
            assert q&z==0;z|=q
        assert c[z]<=K and z in feasible
        pairs=[(a,b) for i,q in enumerate(frozen) for t in frozen[:i]
               for a in range(n) if q>>a&1 for b in range(n) if t>>b&1]
        charged=0
        for a,b in pairs:
            assert (a,b) not in H and (b,a) not in H
            u,v=1<<a,1<<b
            eta=max(f[s|u]+f[s|v]-f[s|u|v]-f[s]
                    for s in range(1<<n) if not s&(u|v))
            if case%2:assert eta==0
            charged+=eta
        assert sum(f[q] for q in frozen)-f[z]<=charged
        assert f[z]>=E0-W*lost-charged
        totals['cross_frozen_pairs']+=len(pairs)
    return totals

def constants():
    ans=[]
    with localcontext() as ctx:
        ctx.prec=65
        for h in [D(0),D("0.1"),D("0.25"),D("0.5"),D("0.75"),D(1)]:
            a,b=D(0),D(1)
            for j in range(150):
                r=(a+b)/2
                d=(1-r)**3-4*r*r*(2-h-h*r)
                if d>0:a=r
                else:b=r
            r=(a+b)/2
            val=1-h/(1/r+4*(1-h*r)/(1-r)**2)
            t=(5-4*h).sqrt()
            assert abs(r-1/(2+t))<D('1e-40')
            assert abs(val-(1-h*(t+1)/(2*(t+2)**2)))<D('1e-40')
            if 0<h<1:assert val>1-h/9
            if h==1:assert abs(val-D(8)/9)<D("1e-40")
            ans.append((str(h),format(r,'.9f'),format(val,'.9f')))
    return ans

if __name__=='__main__':
    print("exact curvature examples and enumerated states:",row_replay())
    print("small all-support LP audits:",dict(two_candidates_small()))
    print("soft separator audits:",dict(check_soft()))
    print("kappa, r, certified formula numeric:",constants())
