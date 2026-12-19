#!/usr/bin/env python3
"""Tanwei #434: rational threshold tests and high-precision path shooting."""
from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from random import Random
from decimal import Decimal as D, localcontext

def subsets(S):
    L=sorted(S)
    for i in range(len(L)+1):
        for T in combinations(L,i):yield frozenset(T)
def mass(w,S):return sum(w[v] for v in S)
def out(E,A):return sum(c for u,v,c in E if (u in A)!=(v in A))
def solve_cut(w,E):
    V=frozenset(range(len(w))); M=sum(w)
    h=min(F(out(E,S),min(mass(w,S),M-mass(w,S))) for S in subsets(V) if S and S!=V)
    SS=[S for S in subsets(V) if S and S!=V and out(E,S)==h*min(mass(w,S),M-mass(w,S))]
    if len(SS)!=2:return
    U=min(SS,key=lambda q:mass(w,q)); Dd=V-U
    A=mass(w,U);B=mass(w,Dd)
    if A==B:return
    assert A<B
    d=[sum(c for a,b,c in E if (a in U)!=(b in U) and i in (a,b)) for i in V]
    EU=[(u,v,c) for u,v,c in E if u in U and v in U]
    ED=[(u,v,c) for u,v,c in E if u in Dd and v in Dd]
    assert mass(d,U)==mass(d,Dd)==h*A
    hi={}
    for T in subsets(U):
        if T and T!=U:
            c=out(EU,T); b=mass(d,T)-h*mass(w,T)
            assert abs(b)<c
            hi[T]=F(b,c)
    low={}; cand=[]; tangent=[]
    for T in subsets(Dd):
        if T and T!=Dd:
            x=mass(w,T); c=out(ED,T); y=mass(d,T)
            low[T]=(x,c,y)
            if 2*x<B-A:
                assert c-h*x>y
                t=F(y,c-h*x);s=F(A,B-2*x)
                if t>s:cand.append((t,T))
                if t==s:tangent.append(T)
    r0=F(A,B);rU=max([F(0)]+list(hi.values()));rD=max([F(0)]+[t for t,T in cand])
    return h,U,Dd,d,ED,hi,low,r0,rU,rD,tangent

def gap_lows(T,w,ED,d,A,B,h,R):
    t=mass(w,T); c=out(ED,T); y=mass(d,T)
    return min(y-R*(c-h*t),-(h*A-y)+R*(h*(B-t)-c))
def verify():
    rng=Random(434); audit=Counter()
    for j in range(220):
        n=rng.randrange(3,8)
        w=[rng.randrange(1,10) for _ in range(n)]
        E=[(rng.randrange(i),i,rng.randrange(1,8)) for i in range(1,n)]
        if j%2:
            E.extend((*rng.sample(range(n),2),rng.randrange(1,8)) for i in range(j%4))
        X=solve_cut(w,E)
        if X is None:continue
        h,U,DD,d,ED,hi,low,r0,rU,rD,tangent=X
        if tangent:
            audit['random_tangencies']+=1
            continue
        A=mass(w,U);B=mass(w,DD)
        r=max(r0,rU,rD)
        if r==r0:
            assert all(gap_lows(T,w,ED,d,A,B,h,r)<0 for T in low)
        else:
            if r==rD:
                assert max(gap_lows(T,w,ED,d,A,B,h,r) for T in low)==0
        for R in [r,(r+1)/2,F(1)]:
            gs=[gap_lows(T,w,ED,d,A,B,h,R) for T in low]
            assert max(gs,default=F(-1))<=0
            if R>r:assert max(gs,default=F(-1))<0
            for k in range(5):
                z={u:rng.randrange(8) for u in DD}
                mi=min(z.values());z={u:v-mi for u,v in z.items()}
                IV=min(R*sum(w[i]*abs(v-z[i]) for i in DD)-A*v for v in z.values())
                direct=sum(d[i]*z[i] for i in DD)-R*sum(c*abs(z[u]-z[v]) for u,v,c in ED)+h*IV
                layers=sum(gap_lows({i for i in DD if z[i]>=a},w,ED,d,A,B,h,R)
                           for a in range(1,max(z.values())+1))
                assert direct==layers
                audit['quantile_coarea']+=1
        audit['unique_unbalanced_cases']+=1
    return dict(audit)

def de(a):
    a=F(a)
    return D(a.numerator)/D(a.denominator)
def pow_(a,e):return (a.ln()*e).exp() if a else D(0)
def sp(a,e):return pow_(a,e) if a>=0 else -pow_(-a,e)
def shoot(lam,w,c,eta):
    y=D(1); values=[y]; s=w[0]
    for i,e in enumerate(c,1):
        y-=sp(lam*s/e,1/eta)
        values.append(y); s+=w[i]*sp(y,eta)
    return s,values
def get_shot(w,c,h,diff,eta,coeff):
    ww=list(map(de,w));cc=list(map(de,c))
    h=de(h)
    delta=D('.3')*max(abs(coeff),D('.3'))
    lo=coeff-delta;hi=coeff+delta
    slo,fs=shoot(h+lo*diff,ww,cc,eta)
    shi,fs=shoot(h+hi*diff,ww,cc,eta)
    assert slo>0>shi,(eta,lo,hi,slo,shi,w,c)
    for i in range(100):
        a=(lo+hi)/2
        z,fs=shoot(h+a*diff,ww,cc,eta)
        if z>0:lo=a
        else:hi=a
    a=(lo+hi)/2
    assert abs(a-coeff)<D('.19')
    return a

def named():
    rows=[]
    with localcontext() as ctx:
        ctx.prec=225
        for w,c,rr,exp,coeff,name in [
            ([1,1,4],[1,F(5,2)],F(2,3),F(2,3),-1,'low'),
            ([1,1,4],[1,5],F(1,5),F(1,5),1,'center'),
            ([1,1,4],[F(3,2),2],F(2,3),F(2,3),F(-1,2),'high'),
            ([1,1,4],[2,2],F(1,2),F(1,2),F(1,2),'high-center competition'),
            ([1,1,1,6],[2,4,3],F(1,2),F(1,4),F(-1,3),'square cancellation')]:
            h,U,DD,d,ED,hi,low,r0,rU,rD,tang=solve_cut(w,[(i,i+1,a) for i,a in enumerate(c)])
            assert h==1 and not tang
            assert max(r0,rU,rD)==rr
            z=[]
            for a in [30,60,120]:
                eta=D(1)/a
                x=get_shot(w,c,h,eta*pow_(de(exp),1/eta),eta,de(coeff))
                z.append(format(x,'.10f'))
            rows.append((name,str(exp),str(coeff),z))
        X=solve_cut([1,1,4],[(0,1,1),(1,2,4)])
        assert X[-1]==[frozenset([1])]
        for eta in [D(1)/7,D(1)/2,D(1),D(2),D(4)]:
            q=pow_(D(1)/4,1/eta)
            assert abs(D(1)-4*pow_(q,eta))<D('1e-215')
            assert abs(shoot(D(1),[D(1),D(1),D(4)],[D(1),D(4)],eta)[0])<D('1e-215')
    return rows
if __name__=='__main__':
    print("exact cut and quantile audits:",verify())
    for row in named():print(row)
