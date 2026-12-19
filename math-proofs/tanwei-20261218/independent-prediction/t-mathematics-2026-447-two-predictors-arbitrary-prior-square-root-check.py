#!/usr/bin/env python3
"""TV #447: two independent observers, arbitrary label masses; stdlib."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from itertools import product
from random import Random
from math import log, sqrt

def d(x): return D(x.numerator)/D(x.denominator) if isinstance(x,Q) else D(x)
def prefixes(x):
    z=0
    for v in x:z+=v;yield z

def exact_transport(r,s,p):
    # 2 guesses. Fix minimum label price zero. Integer break-equations
    # differences are 0,1,2 or their negatives; anchored vertices are integral.
    m=len(p)
    out=None
    for t in product(range(3),repeat=m):
        if min(t):continue
        q=sum(pj*tj for pj,tj in zip(p,t))
        for i,a in enumerate(r):
            for j,b in enumerate(s):
                if a and b:q+=a*b*max((1 if k==i else 0)+(1 if k==j else 0)-t[k] for k in range(m))
        if out is None or q<out:out=q
    return out

def exact_delta(r,s,p):
    m=len(p);b=Q(0)
    for z in range(1<<m):
        H=[i for i in range(m) if z>>i&1]
        gap=sum(r[i] for i in H)*sum(s[i] for i in H)-sum(p[i] for i in H)
        b=max(b,gap)
    return b

def template(p):
    a=sorted(p,reverse=True); S=[D(0)]+[d(v).sqrt() for v in prefixes(a)]
    return [v-u for u,v in zip(S,S[1:])]

rng=Random(447)
with localcontext() as ctx:
    ctx.prec=60
    trials=0
    for m in (2,3,4,5):
        for _ in range(65):
            RR=[]
            for _ in (0,1,2):
                a=[rng.randint(1,10) for _ in range(m)]
                RR.append([Q(z,sum(a)) for z in a])
            r,s,p=RR
            opt=exact_transport(r,s,p); delta=exact_delta(r,s,p)
            x=sorted((d(a*b).sqrt() for a,b in zip(r,s)),reverse=True)
            ps=[D(0)]+[min(D(1),(d(a)+d(delta)).sqrt()) for a in prefixes(sorted(p,reverse=True))]
            b=[z-y for y,z in zip(ps,ps[1:])]
            eps=D('1e-52')
            assert all(u<=v+eps for u,v in zip(prefixes(x),prefixes(b)))
            q=template(p)
            assert d(opt)-1<=sum(v*v for v in x)-d(delta)+eps
            assert sum(v*v for v in x)<=sum(v*v for v in b)+eps
            assert sum(v*v for v in b)-d(delta)<=sum(v*v for v in q)+eps
            trials+=1
    print(trials,"exact integer-price transportation optima checked against the real-valued envelope.")
    n=0
    for m in (2,3,8,40,256,1024):
        p=[Q(1,m)]*m
        r=template(p)
        assert all(abs(a*a-b*b-d(v))<D('1e-54') for a,b,v in zip(prefixes(r),[D(0)]+list(prefixes(r))[:-1],p))
        g=sum(z*z for z in r)
        print("uniform labels",m,"optimal success",round(1+g,10),"excess*m/log m",round(float(m*g)/log(m),7))
    for _ in range(60):
        m=rng.randint(2,11); a=sorted([rng.randint(1,25) for _ in range(m)],reverse=True)
        p=[Q(z,sum(a)) for z in a]
        q=template(p)
        for z in range(1<<m):
            H=[i for i in range(m) if z>>i&1]
            assert sum(q[i] for i in H)**2<=d(sum(p[i] for i in H))+D("1e-54")
        n+=1
    print(n,"arbitrary-prior template Hall tests.")

q=[Q(2,3),Q(1,5),Q(2,15)]
p=[a*a-b*b for a,b in zip(prefixes(q),[Q(0)]+list(prefixes(q))[:-1])]
assert p==sorted(p,reverse=True)
R=1+sum(a*a for a in q)
assert exact_transport(q,q,p)==R
for j in (3,5,7,10,13,20,30):
    t=Q(1,2**j)
    r=[q[0]+t,q[1]-t,q[2]];s=[q[0]-t,q[1]+t,q[2]]
    v=exact_transport(r,s,p)
    assert 2*t*t<=R-v<=4*t*t
    assert sum(abs(a-b) for a,b in zip(r,s))/2==2*t
    print("sharp bias instability",t,"(deficit)/t^2 =", (R-v)/(t*t))

# Concrete sharpness of the 2:1 activity threshold, with tied leading classes.
p=[Q(2,5),Q(2,5),Q(1,5)]
w1,w2=Q(3,2),Q(1)
v,t=Q(1,8),Q(1,32)
r=[p[0]+t,p[1]-t,p[2]]
s=[1-v,v,Q(0)]
assert t<=r[0]*s[1]
score=w1*(1-t)+w2*(sum(a*b for a,b in zip(r,s))+t)
assert score-(w1+w2*p[0])==Q(1,128)
print("unequal-score activity control: exact improvement 1/128 below the 2:1 threshold")
