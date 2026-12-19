#!/usr/bin/env python3
"""TV #443: leave-one-coordinate Bayes errors, stdlib checks."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, pi, sqrt, exp, log
from decimal import Decimal as D, localcontext

def d(x): return D(x.numerator)/D(x.denominator) if isinstance(x,Q) else D(x)
def terms(n,r):
    if r==0: return [r+1]+[r]*n
    if r==1: return [r-1]*n+[r]
    t=(1-r)**n
    out=[t]
    for j in range(n):
        t=t*(n-j)*r/((j+1)*(1-r))
        out.append(t)
    return out
def tail(n,k,r):
    if k<=0:return r*0+1
    return sum(terms(n,r)[k:])
@lru_cache(None)
def dp(n,p):
    if not p or p==1:return D(0),0,D(0)
    pp=d(p)
    out=(d(n)*min(pp,1-pp),0,D(0))
    for k in range(1,n+1):
        l,r=D(0),D(1)
        for _ in range(148):
            m=(l+r)/2
            if tail(n,k,m)<pp:l=m
            else:r=m
        q=(l+r)/2
        a=tail(n-1,k-1,q)
        b=tail(n-1,k,q)
        err=n*(pp+q-2*q*a)
        risk=n*((1-q)*min(b,1-b)+q*min(a,1-a))
        assert risk<=err+D("1e-40")
        if err<out[0]:out=(err,k,q)
    return out
def event_risk(mask,n,r):
    probs=[(1-a,a) for a in r]
    v=list(product((0,1),repeat=n))
    mass=[]
    for x in v:
        z=Q(1)
        for i,b in enumerate(x): z*=probs[i][b]
        mass.append(z)
    base=sum(z for j,z in enumerate(mass) if mask>>j&1)
    ans=Q(0)
    for i in range(n):
        for b in (0,1):
            pos=sum(z for j,(x,z) in enumerate(zip(v,mass)) if (mask>>j&1) and x[i]==b)
            ans+=min(pos,probs[i][b]-pos)
    return base,ans

with localcontext() as ctx:
    ctx.prec=55
    count=0
    for r in [(Q(1,3),Q(2,5)),(Q(1,2),)*3,(Q(1,3),Q(1,2),Q(2,3)),
              (Q(1,2),Q(1,2),Q(1,3),Q(2,3))]:
        n=len(r)
        for z in range(1,(1<<(1<<n))-1):
            p,risk=event_risk(z,n,r)
            val,k,q=dp(n,min(p,1-p))
            assert d(risk)+D('1e-40')>=val
            count+=1
    z=dp(3,Q(1,2))
    assert abs(z[0]-D('0.75'))<D('1e-40') and z[1]==2
    assert event_risk(232,3,(Q(1,2),)*3)==(Q(1,2),Q(3,4))
    print(count,"exact rational events versus high-precision profile;",dp.cache_info().currsize,"mass parameters")
    for n,p in ((2,Q(1,2)),(4,Q(1,2)),(8,Q(1,3)),(8,Q(9,20))):
        val,k,r=dp(n,p)
        a=tail(n-1,k-1,r);b=tail(n-1,k,r)
        assert a>=D(".5")-D("1e-40") and b<=D(".5")+D("1e-40")
        print(n,str(p),k,round(r,8),round(val,8))

def binom_gain(n,p):
    out=(max(0,n*(2*p-1)),0,0)
    for k in range(1,n+1):
        l,r=0.,1.
        for _ in range(46):
            m=(l+r)/2
            if tail(n,k,m)<p:l=m
            else:r=m
        q=(l+r)/2
        g=n*q*(2*tail(n-1,k-1,q)-1)
        if g>out[0]:out=(g,k,q)
    return out
def pless(k,l):
    if k<=0:return 0.
    t=exp(-l);s=t
    for j in range(1,k):
        t*=l/j;s+=t
    return s
def poisson_gain(p):
    cap=4*p*(1-p)/(1-2*p)**2
    g=0.
    for k in range(1,int(cap/p)+1):
        if pless(k,cap)>1-p:break
        l,r=0.,cap
        for _ in range(56):
            z=(l+r)/2
            if pless(k,z)>1-p:l=z
            else:r=z
        z=(l+r)/2
        g=max(g,z*(1-2*pless(k-1,z)))
    return g
for n in (12,32,64,112):
    g,k,q=binom_gain(n,.5)
    assert abs(g/sqrt(n)-1/sqrt(2*pi))<.02
    assert g>n*(1-.5**(1/n))
    print("half",n,k,round(g/sqrt(n),8))
for p in (.1,.25,.4):
    G=poisson_gain(p)
    for n in (32,96):
        v,k,q=binom_gain(n,p)
        cap=4*p*(1-p)/(1-2*p)**2
        assert abs(v-G)<=2*cap*cap/n+1e-11
    print("Poisson",p,round(G,8),round(v,8),k)
for t in (.1,.35):
    n=112;p=.5-t/sqrt(n)
    g,k,q=binom_gain(n,p)
    measured=(n*(.5-p)+g)/sqrt(n)
    assert abs(measured-sqrt(t*t+1/(2*pi)))<.016
    print("critical window",t,round(measured,8),round(sqrt(t*t+1/(2*pi)),8))
