#!/usr/bin/env python3
"""TV #444. Author diagnostic replay of the large-p prefactor, Python stdlib."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import prod
def d(x): return D(x.numerator)/D(x.denominator) if isinstance(x,Q) else D(x)
def ray(p,x,mass,edges,diam):
    # Scaled quotient; exact p-center equation solved with Decimal bisection.
    n=len(x); a=min(x); b=max(x)
    for _ in range(254):
        v=(a+b)/2
        g=sum(mass[i]*(abs(v-x[i])**(p-1))*(1 if v>=x[i] else -1) for i in range(n))
        if g<0:a=v
        else:b=v
    mid=(a+b)/2
    E=sum(c*(abs(x[u]-x[v])/ell)**p for u,v,ell,c in edges)
    W=sum(mi*(abs(z-mid)/(diam/2))**p for z,mi in zip(x,mass))
    return E/W
def path(ell,weights,mass,p):
    diam=sum(ell)
    step=[e*(e/w)**(D(1)/(p-1)) for e,w in zip(ell,weights)]
    scale=diam/sum(step)
    x=[D(0)]
    for z in step:x.append(x[-1]+scale*z)
    ec=sum(w*(abs(x[i+1]-x[i])/e)**p for i,(e,w) in enumerate(zip(ell,weights)))
    assert abs(ec-diam**p/(sum(step)**(p-1)))<D("1e-65")
    A=prod((w/e)**(e/diam) for e,w in zip(ell,weights))
    return diam*A/(2*(mass[0]*mass[-1]).sqrt()),ray(p,x,mass,[(i,i+1,e,w) for i,(e,w) in enumerate(zip(ell,weights))],diam)

def star_side(l,alpha,c,m):
    # Norm-maximizing positive endpoint vector, normalized to total terminal mass 1.
    a=[(w/l)**(l/alpha) for w in c]
    ex=alpha/(alpha-l)
    t=[mi/ai for mi,ai in zip(m,a)]
    B=sum(z**ex for z in t)**(D(1)/ex)
    x=[(z/B)**(ex-1)/(B*ai) for z,ai in zip(t,a)]
    assert abs(sum(m_i*x_i for m_i,x_i in zip(m,x))-1)<D("1e-67")
    # psi^l = B^-alpha, independently check from sum c/l e^(-y_a/l).
    psi=sum(w/l * z**(alpha/l) for w,z in zip(c,x))
    assert abs(psi**l-B**(-alpha))<D("1e-67")
    return B,x

def double_star(lA,lB,L,cA,cB,c0,mA,mB,mcent,p):
    diam=lA+L+lB; alpha=diam/2
    BA,xA=star_side(lA,alpha,cA,mA)
    BB,xB=star_side(lB,alpha,cB,mB)
    G= (c0/L)**(L/diam)/(BA*BB).sqrt()
    yA=[-alpha*z.ln() for z in xA]; yB=[alpha*z.ln() for z in xB]
    yL=lA*G.ln()+alpha*BA.ln()
    yR=-lB*G.ln()-alpha*BB.ln()
    va=len(yA)+2
    x=[y/p for y in yA]+[lA+yL/p,lA+L+yR/p]+[diam+y/p for y in yB]
    ed=[(i,va-2,lA,w) for i,w in enumerate(cA)]+[(va-2,va-1,L,c0)]+[(va-1,va+i,lB,w) for i,w in enumerate(cB)]
    y=yA+[yL,yR]+yB
    W=sum(w*((y[v]-y[u])/ell).exp() for u,v,ell,w in ed)
    assert abs(W-diam*G)<D("1e-65")
    return diam*G/2,ray(p,x,mA+mcent+mB,ed,diam)
with localcontext() as ctx:
    ctx.prec=83
    seq=(64,128,256,512,1024)
    tests=[]
    for p in seq:
        cases=[
          path(list(map(D,[1,2,1])),list(map(D,[2,5,3])),list(map(D,[2,1,3,4])),p),
          path(list(map(d,[Q(2,3),Q(5,4),Q(23,11),Q(2,5)])),list(map(D,[3,7,2,4])),list(map(D,[1,3,4,5,6])),p),
          double_star(D(1),D(1),D(1),[D(1)]*8,[D(1)]*8,D(1),[D(1)]*8,[D(1)]*8,[D(1)]*2,p),
          double_star(D(1),D(2),D(2),list(map(D,[1,5,3])),list(map(D,[4,1,7,2])),D(3),list(map(D,[2,1,4])),list(map(D,[1,6,2,1])),[D(2),D(3)],p)]
        assert abs(cases[2][0]-D(3)/4)<D('1e-75')
        assert max(abs(est/const-1) for const,est in cases)<D(12)/p
        print(p,[(round(const,10),round(est,10)) for const,est in cases])
        tests.extend(cases)
    for r,s in ((2,3),(3,8),(4,4)):
        # K_{r,s}: singleton diametral pair. f=(0,2,1,...,1) gives exact trial s
        # or r at every p; for D=2 the proven prefactor is min(r,s).
        n=r+s
        edges=[(i,j,D(1),D(1)) for i in range(r) for j in range(r,n)]
        x=[D(0),D(2)]+[D(1)]*(n-2)
        assert abs(ray(127,x,[D(1)]*n,edges,D(2))-s)<D("1e-67")
    print("20 high-p trials; 3 exact K_r,s profiles; 2 weighted path minimum-energy identities")
