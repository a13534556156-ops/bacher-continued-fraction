"""Tanwei #458 author replay. Standard Python 3."""
from fractions import Fraction as F
from math import exp, log, sqrt, pi, gamma, fsum
from random import Random

def qp(q,z):
    a=1+z;b=1-z
    if -1<=z<=1:
        u=(a**(q+1)+b**(q+1))/(q+1)
        D=a**q-b**q
    else:
        a=1+abs(z);b=abs(z)-1
        u=(a**(q+1)-b**(q+1))/(q+1)
        D=(a**q-b**q)*(1 if z>0 else -1)
    B=u**(1/q);Bd=(B/u)*D/q
    return B,Bd

def simfun(Fn,a,b,N):
    d=(b-a)/N
    return d/3*(Fn(a)+Fn(b)+fsum((2 if i%2==0 else 4)*Fn(a+i*d) for i in range(1,N)))

def block(p,v,z,M=1.):
    q=p/(p-1);b,bd=qp(q,z)
    c=b-z*bd; u=bd
    def h(y):
        a=abs(c+y*u)
        return exp(p*(log(a/M)-v*y*y/2)) if a else 0.
    return simfun(h,-1,1,1400)

def fit_cells():
    rng=Random(458); pairs=0
    for p in [128,512,2048,8192]:
        q=p/(p-1)
        for i in range(15):
            n=2+i%7; z=[(rng.random()*4-2) for _ in range(n)]
            w=[rng.random()+.1 for _ in range(n)]; W=sum(w); w=[x/W for x in w]
            scale=1/sqrt(p)
            H=[qp(q,x*scale)[0] for x in z]
            c=fsum(r/h for r,h in zip(w,H))
            u=fsum(r*x*scale/h for x,r,h in zip(z,w,H))
            norm=c*qp(q,u/c)[0]
            mean=fsum(r*x for r,x in zip(w,z))
            var=fsum(r*(x-mean)**2 for r,x in zip(w,z))
            t=-p*log(norm)
            assert abs(t-var)<(110/p)*max(1,var)
            pairs+=1
    return pairs

def parabola(y,z):
    # Exact-in-form integral |s^2 - .25 + y + zs| on [-1,1].
    c=y-.25; D=z*z-4*c
    u=(-z-sqrt(D))/2;v=(-z+sqrt(D))/2
    assert -1<u<v<1
    F=lambda x:x**3/3+z*x*x/2+c*x
    return F(1)-F(-1)-2*(F(v)-F(u))

def twozero():
    for h in [1e-3,3e-4,1e-4]:
        q=parabola(0,0)
        diag=[(parabola(h,0)+parabola(-h,0)-2*q)/(q*h*h),
              (parabola(0,h)+parabola(0,-h)-2*q)/(q*h*h)]
        assert abs(diag[0]-8)<.0001 and abs(diag[1]-2)<.0001
    v=10; ratio=sqrt((v-8)*(v-2))/v
    assert ratio==.4
    return ratio

def quartic_row(p):
    q=p/(p-1); peak=qp(q,0)[0]
    def h(z):
        y=z/p**.25
        if abs(y)>1:return 0.
        v=qp(q,y)[0]
        return exp(p*(log(v/peak)-y*y))
    val=simfun(h,-4,4,4000)
    # int exp(-z^4/2) dz = 2^(1/4) Gamma(1/4)/2.
    return val,2**.25*gamma(.25)/2

def replay():
    m=fit_cells();d=twozero();runs=0
    for v in [2.,3.,5.,10.]:
        for p in [128,512,2048,8192]:
            ref=block(p,v,0)
            root=qp(p/(p-1),0)[0]**p
            analytic=root*sqrt(2*pi/(v*p))
            assert abs(ref/analytic-1)<1e-7
            vals=[block(p,v,z) for z in [0,.25/p**.25,.5/p**.25,1/p**.25,1.5/p**.25]]
            ratio=max(vals)/ref
            assert ratio<1+100/p
            if v==2.:
                r,target=quartic_row(p)
                assert abs(r/target-1)<12/sqrt(p)
            runs+=1
        print(f"v={v:g}: p={p:g}, centered sqrt(p) norm^p={sqrt(p)*ref:.8f}, predicted={exp(-.5)*sqrt(2*pi/v):.8f}; sampled max/center={ratio:.8f}")
    sides=0
    for v in [1.25,1.55,1.85]:
        t=sqrt(2/v-1); M=exp(-v*t*t/2)*(1+t*t)
        a=1+t; b=1-t
        ent=(a*a*(log(a)/2-.25)+b*b*(log(b)/2-.25))/(1+t*t)-log(1+t*t)
        predicted=exp(ent)*sqrt(2*pi/(v*(3-v)))
        for p in [128,512,2048,8192]:
            out=sqrt(p)*block(p,v,t,M)
            assert abs(out/predicted-1)<25/p
            sides+=1
        print(f"two sign peaks v={v}: at one row {out:.8f}, one-peak limit {predicted:.8f}")
    cross=0
    for c in [-2,1,2]:
        goal=sqrt(pi)*exp(-.5+max(c,0)**2/8)
        err=100.
        for p in [256,1024,4096,8192]:
            v=2-c/sqrt(p); t=sqrt(2/v-1) if v<2 else 0.
            M=exp(-v*t*t/2)*(1+t*t)
            z=sqrt(p)*block(p,v,t,M)*M**p
            assert abs(z-goal)<err
            err=abs(z-goal);cross+=1
        print(f"merging c={c}: row trial={z:.8f}, limit={goal:.8f}")
    print("PASS:",m,"mixture variance checks;",runs,"single rank-two controls;",sides,
          "two-peak controls;",cross,"merging controls; two-zero determinant factor",d)
if __name__=="__main__":replay()
