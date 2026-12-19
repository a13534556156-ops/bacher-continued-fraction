#!/usr/bin/env python3
"""Tanwei #433 exact cut/mincut/critical-cone checks and Decimal trials."""
from fractions import Fraction as F
from collections import Counter,deque
from itertools import product, combinations
from random import Random
from decimal import Decimal as D, localcontext

def subsets(S):
    L=sorted(S)
    for i in range(len(L)+1):
        for C in combinations(L,i):yield frozenset(C)
def info(V,w,E):
    rec={S:(sum(c for T,c in E if T&S and T-S),min(sum(w[i] for i in S),sum(w[i] for i in V-S)))
         for S in subsets(V) if S and S!=V}
    h=min(F(c,d) for c,d in rec.values())
    best=[S for S,(c,d) in rec.items() if F(c,d)==h]
    assert all(2*sum(w[i] for i in S)==sum(w) for S in best)
    return h,best
def calc(S,w,E,h):
    x=[(F(c),frozenset(T&S)) for T,c in E if T&S and T-S]
    inn=[(F(c),frozenset(T)) for T,c in E if T<=S]
    B={}
    for R in subsets(S):
        C=sum(c for c,T in inn if T&R and T-R)
        b=sum(c for c,T in x if T<=R)-h*sum(w[i] for i in R)
        if R and R!=S:assert b<C
        B[R]= b,C
    return B,x,inn
def rho1(B):
    return max([F(0)]+[F(b,c) for b,c in B.values() if c])

def mincut(arcs,n,s,t):
    cap=[{} for i in range(n)]
    for a,b,c in arcs:
        cap[a][b]=cap[a].get(b,F(0))+c
        cap[b].setdefault(a,F(0))
    out=F(0)
    while True:
        prev={s:None};q=deque([s])
        while q and t not in prev:
            u=q.popleft()
            for v,c in cap[u].items():
                if c and v not in prev:prev[v]=u;q.append(v)
        if t not in prev:r=set(prev);break
        v=t;off=[]
        while v!=s:
            u=prev[v];off.append((u,v));v=u
        f=min(cap[u][v] for u,v in off)
        for u,v in off:cap[u][v]-=f;cap[v][u]+=f
        out+=f
    assert out==sum(c for u,v,c in arcs if u in r and v not in r)
    return out,r

def gadget(S,w,h,x,inn,t):
    ss=0;tt=1;n=2;idx={}
    arcs=[]
    for i in sorted(S):
        idx[i]=n;n+=1
        arcs.append((idx[i],tt,h*w[i]))
    big=1+h*sum(w[i] for i in S)+sum(c for c,T in x)+t*sum(c for c,T in inn)
    for c,T in inn:
        a,b=n,n+1;n+=2
        arcs.append((a,b,t*c))
        for v in T:arcs.append((idx[v],a,big));arcs.append((b,idx[v],big))
    for c,T in x:
        a=n;n+=1
        arcs.append((ss,a,c))
        for v in T:arcs.append((a,idx[v],big))
    y,z=mincut(arcs,n,ss,tt)
    R=frozenset(i for i in S if idx[i] in z)
    return sum(c for c,T in x)-y,R

def arbitrary_audits():
    r=Random(433);stats=Counter()
    for j in range(110):
        n=2*r.choice([2,3,4,5]); w=[1]*n; V=frozenset(range(n))
        S=frozenset(range(n//2)); C=V-S
        E=[]
        for A in (S,C):
            a=sorted(A)
            E.extend((frozenset((a[i-1],a[i])),r.randrange(25,40)) for i in range(1,len(a)))
            if j%3:
                for _ in range(3):
                    T=frozenset(r.sample(a,r.randrange(2,len(a)+1)))
                    E.append((T,r.randrange(1,5)))
        for _ in range(r.randrange(1,7)):
            a=r.sample(sorted(S),r.randrange(1,len(S)+1))
            b=r.sample(sorted(C),r.randrange(1,len(C)+1))
            E.append((frozenset(a+b),r.randrange(1,4)))
        h,best=info(V,w,E)
        assert set(best)=={S,C}
        for A in best:
            B,x,inn=calc(A,w,E,h)
            rr=rho1(B)
            assert 0<=rr<1
            for theta in [F(0),F(1,3),F(1),rr,rr/2]:
                a,T=gadget(A,w,h,x,inn,theta)
                assert a==B[T][0]-theta*B[T][1]==max(b-theta*c for b,c in B.values())
                stats['mincut_thresholds']+=1
            tight=[T for T,(b,c) in B.items() if c and b==rr*c and rr>0]
            if tight:
                z={a:sum(a in T for T in tight) for a in A}
                # A max/min chosen on the sum of generators is valid in each generator.
                for _,T in inn:
                    u=min(T,key=z.get); v=max(T,key=z.get)
                    assert all((u in Q)<=min(i in Q for i in T) for Q in tight)
                    assert all((v in Q)>=max(i in Q for i in T) for Q in tight)
                stats['critical_generators']+=len(tight)
            for _ in range(10):
                z={i:r.randrange(8) for i in A};t=min(z.values())
                for i in z:z[i]-=t
                L=sum(c*min(z[i] for i in T) for c,T in x)-h*sum(w[i]*z[i] for i in A)
                V1=sum(c*(max(z[i] for i in T)-min(z[i] for i in T)) for c,T in inn)
                B1=C1=0
                for k in range(1,max(z.values())+1):
                    zT=frozenset(i for i in A if z[i]>=k)
                    b,c=B[zT]; B1+=b;C1+=c
                assert (L,V1)==(B1,C1) and L<=rr*V1
                stats['threshold_coarea']+=1
    return stats

def de(z):
    z=F(z);return D(z.numerator)/D(z.denominator)
def pow_(z,p):return (z.ln()*p).exp() if z else D(0)
def pquot(f,w,E,p,use_half=False):
    lo,hi=min(f),max(f)
    if not use_half:
        for _ in range(600):
            a=(lo+hi)/2
            if a==lo or a==hi:break
            X=sum(de(u)*pow_(a-v,p-1) for v,u in zip(f,w) if v<a)
            Y=sum(de(u)*pow_(v-a,p-1) for v,u in zip(f,w) if v>a)
            if X>Y:hi=a
            else:lo=a
    a=(lo+hi)/2
    dd=sum(de(u)*pow_(abs(v-a),p) for v,u in zip(f,w))
    ee=sum(de(c)*pow_(max(f[i] for i in T)-min(f[i] for i in T),p) for T,c in E)
    return ee/dd

def named():
    V=frozenset(range(4))
    P4=[({0,1},1),({1,2},1),({2,3},1)]
    W4=[({0,1},1),({1,2},2),({2,3},3),({3,0},2)]
    C4=[(s,1) for s,c in W4]
    all4=[(set(V),1)]
    hyp=[({0,1},1),({2,3},1),({0,1,2},1)]
    rows=[]
    with localcontext() as ctx:
        ctx.prec=145
        for w,E,r0,c0,Z,case in [
            ([1]*4,P4,F(1,2),F(1,2),[0,1,1,0],"P4"),
            ([1,2,2,1],P4,F(1,3),F(2,9),[0,1,1,0],"normalized P4"),
            ([1]*4,W4,F(1,2),F(1),[0,0,1,1],"mixed 4-cycle"),
            ([1]*4,hyp,F(1,2),F(1,4),[0,0,1,0],"3-hyperedge"),
            ([1]*4,C4,F(0),F(0),[0]*4,"flat 4-cycle"),
            ([1]*4,all4,F(0),F(0),[0]*4,"one big hyperedge")]:
            h,best=info(V,w,E)
            vec=[]
            for S in best:
                B,*_=calc(S,w,E,h)
                vec.append(rho1(B))
            assert max(vec)==r0
            if case=="mixed 4-cycle":assert set(vec)=={0,F(1,2)}
            if not r0:
                assert abs(pquot([D(1),D(1),D(0),D(0)],w,E,D('1.9'),True)-de(h)*pow_(D(2),D('.9')))<D('1e-140')
                if case=="flat 4-cycle":
                    assert pquot([D(1),D('.5'),D(0),D('.5')],w,E,D(3),True)<de(h)*pow_(D(2),D(2))
                rows.append((case,str(h),str(r0),str(c0),"-"))
                continue
            S=frozenset([1,2] if case=="mixed 4-cycle" else [0,1])
            LL=VV=0
            for side in (S,V-S):
                B,x,inn=calc(side,w,E,h)
                LL+=sum(c*min(Z[v] for v in T) for c,T in x)-h*sum(w[i]*Z[i] for i in side)
                VV+=sum(c*(max(Z[v] for v in T)-min(Z[v] for v in T)) for c,T in inn)
            assert LL==r0*VV and 2*LL/sum(w)==c0
            eta=D(1)/160; eps=pow_(de(r0),1/eta)
            ff=[1-D(Z[i])*eps if i in S else D(Z[i])*eps for i in V]
            out=pquot(ff,w,E,1+eta,case!="3-hyperedge")
            z=(de(h)*pow_(D(2),eta)-out)/(eta*eps)
            assert abs(z-de(c0))<D('.015')
            rows.append((case,str(h),str(r0),str(c0),format(z,'.8f')))
    return rows
if __name__=='__main__':
    print("exact local certificates:",dict(arbitrary_audits()))
    for item in named():print(item)
