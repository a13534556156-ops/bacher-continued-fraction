#!/usr/bin/env python3
"""#391: exact coarea constants and high-precision shooting controls (stdlib only)."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import product
from random import Random
from math import comb

def d(x):
    if isinstance(x,F):return D(x.numerator)/D(x.denominator)
    return D(x)

def tail(m):
    return [sum(m[k:]) for k in range(len(m))]

def exact_constants(m,C):
    t=tail(m)
    cand=[F(Ck,Tk) for Ck,Tk in zip(C,t)]
    h=min(cand)
    assert cand.count(h)==1
    k=cand.index(h)
    downstream=[h*t[i]/C[i] for i in range(k+1,len(m))]
    upstream=[h*t[k]/(C[i]-h*(t[i]-t[k])) for i in range(k)]
    exponent=max(downstream+upstream+[F(0)])
    W=sum(t[i] for i in range(k+1,len(m)) if h*t[i]/C[i]==exponent)
    return h,k,exponent,h*W/t[k]

def shoot(m,C,es,precision=130):
    with localcontext() as ctx:
        ctx.prec=precision
        m,C=[d(x) for x in m],[d(x) for x in C]
        ep=d(es); inv=1/ep
        h=min(x/y for x,y in zip(C,tail(m)))
        def below(lam):
            z=lam*m[-1]
            for i in range(len(m)-1,0,-1):
                if z>=C[i]:return False
                y=(z/C[i])**inv
                if y>=1:return False
                z=lam*m[i-1]+z/(1-y)**ep
            return z<C[0]
        lo,hi=D(0),h
        while hi-lo>D(10)**(-(precision-7)):
            x=(hi+lo)/2
            if below(x):lo=x
            else:hi=x
        return +(h-(hi+lo)/2)

def E_W(n,weights,edges,val,p):
    return (sum(c*abs(val[i]-val[j])**p for i,j,c in edges),
            sum(weights[i]*v**p for i,v in enumerate(val)))

def exact_coarea():
    rng=Random(391)
    tests=0
    for n in range(2,8):
        for rep in range(17):
            w=[rng.randrange(1,8) for i in range(n)]
            E=[(i-1,i,rng.randrange(1,8)) for i in range(1,n)]
            E += [(i,j,rng.randrange(1,6)) for i in range(n) for j in range(i+2,n)
                  if rng.randrange(4)==0]
            def BW(S):
                return (sum(c for i,j,c in E if (i in S)!=(j in S)),sum(w[i] for i in S))
            h=min(F(B,W) for B,W in [BW({i for i in range(1,n) if J>>(i-1)&1})
                    for J in range(1,1<<(n-1))])
            f=[0]+[rng.randrange(5) for i in range(1,n)]
            t=sorted(set(f))
            for p in (1,2,3,5):
                b,v=E_W(n,w,E,f,p)
                edge=sum(c*(max(f[i],f[j])**p-min(f[i],f[j])**p-abs(f[i]-f[j])**p)
                         for i,j,c in E)
                bad=F(0)
                for a,z in zip(t,t[1:]):
                    B,W=BW({i for i in range(n) if f[i]>=z})
                    bad+=(B-h*W)*(z**p-a**p)
                assert h*v-b==edge-bad
                tests+=1
    return tests

checks=0
for n in range(2,10):
    for q in range(2,8):
        m=[comb(n,k)*(q-1)**k for k in range(1,n+1)]
        C=[k*m[k-1] for k in range(1,n+1)]
        h,k,b,pref=exact_constants(m,C)
        assert k==0 and h==F(n*(q-1),q**n-1)
        assert b==F(q**n-1-n*(q-1),(n-1)*(q-1)*(q**n-1))
        assert pref==h*F(q**n-1-n*(q-1),q**n-1)
        checks+=1
with localcontext() as ctx:
    ctx.prec=95
    # d2 first exponent/prefactor by direct high-precision shooting.
    for n,q in [(2,2),(3,2),(3,3),(5,3)]:
        m=[comb(n,k)*(q-1)**k for k in range(1,n+1)]
        C=[k*m[k-1] for k in range(1,n+1)]
        h,k,b,pref=exact_constants(m,C)
        print("Hamming:",n,q,"exact",h,b,pref)
        for den in (12,24,48):
            es=F(1,den)
            delta=shoot(m,C,es)
            ref=d(pref)*d(es)*d(b)**den
            z=delta/ref
            print("  eta=1/",den,"gain/prediction=",format(z,'.12g'),sep="")
            assert abs(z-1)<D("0.32")
    for m,C,b0 in [([1,2,1],[F(3,2),1,1],F(6,7)),
                    ([1,2,1],[5,1,1],F(1,3)),
                    ([1,2,1],[F(10,3),1,1],F(1,3))]:
        h,k,b,pref=exact_constants(m,C)
        assert k==1 and b==b0
        print("Interior exact rate:",m,C,b)
        for den in (40,80,160):
            delta=shoot(m,C,F(1,den))
            print("  eta=1/",den,"gain^(eta)=",format(delta**(D(1)/den),'.12g'),sep="")
            assert abs(delta**(D(1)/den)-d(b))<D("0.12")
    phi=(1+D(5).sqrt())/2
    for den in (30,60,120):
        ul=shoot([1,1],[2,1],F(1,den))*den
        print("Tied path linear coefficient:",den,format(ul,'.14g'))
        assert abs(ul-phi.ln())<D("0.03")
print("Exact Hamming constants / finite coarea identities:",checks,exact_coarea())
