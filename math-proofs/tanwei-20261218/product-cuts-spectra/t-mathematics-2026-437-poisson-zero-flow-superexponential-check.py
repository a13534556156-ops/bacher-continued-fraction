#!/usr/bin/env python3
"""TV #437, Python 3 stdlib; exact affine checks plus Decimal asymptotic replay."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import comb

def divergence(n, edges, f):
    ans = [Q(0)] * n
    for (i,j),v in zip(edges,f):
        ans[i] += v
        ans[j] -= v
    return ans

def cycle(m):
    return [(j,(j+1)%m) for j in range(m)]

AFFINE = [
    ([1,1,-1,0], [1,1,1,1]),
    ([1,1,-1,-1,Q(1,2),0], [1,1,1,1,1,1]),
    ([1,-1,-1,0], [2,1,3,5]),
]
for x, c in AFFINE:
    n = len(x)
    b = divergence(n,cycle(n),[Q(i)*j for i,j in zip(x,c)])
    assert sum(b)==0
    assert divergence(n,cycle(n),[1]*n)==[0]*n
    assert max(map(abs,x))==1 and 1 in x and -1 in x
    # The cycle space has dimension one: nonzero circulation violates one of +/-1.
    for shift in (Q(-7,17), Q(13,11)):
        assert max(abs(Q(xi)+shift/ci) for xi,ci in zip(x,c))>1
EDGES = [(1,2),(2,3),(3,0),(1,4),(4,5),(6,7),(7,0),(0,1),(5,6)]
X = [1,1,-1,1,1,-1,-1,0,0]
H = [1,1,1,0,0,0,0,1,0]
K = [0,0,0,1,1,1,1,1,1]
assert divergence(8,EDGES,X)==[2,2,0,-2,0,-1,-1,0]
assert divergence(8,EDGES,H)==divergence(8,EDGES,K)==[0]*8
# Connected graph, independent H,K: these span the two-dimensional cycle space.
assert len({tuple(sorted(e)) for e in EDGES})==9
def power(x,n):
    return x**n if x >= 0 else -(-x)**n

def root(f,a,b,steps=600):
    assert f(a)<=0<=f(b), (a,b,f(a),f(b))
    for _ in range(steps):
        m=(a+b)/2
        if f(m)<0: a=m
        else: b=m
    return (a+b)/2

def raw(h, x, c, n):
    return sum(power(xi+h/ci,n) for xi,ci in zip(x,c))

def dfrac(x): return D(Q(x).numerator)/D(Q(x).denominator)

with localcontext() as ctx:
    ctx.prec=210
    l2=D(2).ln()
    alpha=l2/2
    A=lambda y:(y/2).exp()-(-y).exp()-(-y/3).exp()
    y0=root(A,D(0),D(4))
    sig=[1,-1,-1]
    cs=list(map(D,[2,1,3]))
    y1=(y0*y0/2)*sum(D(s)*(D(s)*y0/c).exp()/(c*c) for s,c in zip(sig,cs))/sum((D(s)*y0/c).exp()/c for s,c in zip(sig,cs))
    assert -D('0.065') < y1/y0 < -D('0.055')  # nonunit multiplier in third example
    nchecks=0
    for n in (12,24,48,96,160):
        t=1/D(n)
        v=[]
        for xs,cs_int in AFFINE:
            c=list(map(D,cs_int))
            x=list(map(dfrac,xs))
            h=root(lambda h:raw(h,x,c,n),-min(c)/2,min(c)/2)
            assert abs(raw(h,x,c,n))<D("1e-165")
            v.append(h)
        h0,h2,hw=v
        assert h0<0 and h2<0 and hw>0
        # Log of ratio of the true voltage magnitude to its main term.
        log1=n*((-h0).ln()-(alpha*t).ln())
        log2=n*((-h2).ln()-((t/4).ln()-n*l2))
        logw=n*((hw/(t*y0)).ln())-y1/y0
        assert abs(log1)<D('0.043')*t
        assert abs(log2)<D('0.51')*n*(D(2)**(-n))
        assert abs(logw)<t
        print(f"r={n:3d}  square log-ratio={log1:+.4E}  exp-load log-ratio={log2:+.4E}  weighted log-ratio={logw:+.4E}")
        nchecks+=3

    for n in (8,12,20,32,48,64):
        t=1/D(n)
        u0=(1-(-l2*t).exp())/(1+(-l2*t).exp())
        factors=[D(4*comb(n,j)) for j in range(1,n+1,2)]
        def F2(k):
            result=D(0)
            for c in reversed(factors): result=result*k*k+c
            return k*result
        def kk(u):
            if not u: return D(0)
            scale=u**n/(4*n)
            # Scaled solve avoids rounding k to zero. The derivative polynomial
            # avoids subtracting two nearly equal powers on the second cycle.
            def eq(z):
                k=z*scale
                return (F2(k)+k**n-(u-k)**n)/u**n
            return scale*root(eq,D(0),D(1),steps=94)
        def g(u):
            k=kk(u)
            return (1+u)**n-2*(1-u)**n+(u-k)**n
        assert g(0)<0 and g(u0)>-D('1e-190')
        u=root(g,D(0),u0+D('1e-180'),steps=150)
        k=kk(u)
        assert 0<k<u and abs(g(u))<D('1e-40')
        assert abs((F2(k)+k**n)/(u-k)**n-1)<D('1e-26')
        logratio=n*k.ln()-n*(t/4).ln()-n*n*(alpha*t).ln()+alpha*alpha/3
        assert abs(logratio)<D('0.003')*t*t
        print(f"r={n:3d}  zero-core coupled voltage log-ratio={logratio:+.4E}; log voltage={n*k.ln():+.4E}")
        nchecks+=1
print(f"{nchecks} author asymptotic regressions; 4 exact affine templates (not a formal proof)")
