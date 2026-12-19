"""Tanwei #457 author replay. Python 3 standard library."""
from math import pi, sin, exp, expm1, log, sqrt, gamma, log1p
from fractions import Fraction as F
from random import Random

def geom(p):
    I=pi/(p*sin(pi/p))
    U=I**(-p)/(p-1)
    return I,U

def anti_rad(y,c):
    d=(y-c+0.5)%1-0.5
    return 1-2*abs(d)

def sim(g,a,b,n):
    h=(b-a)/n
    return (g(a)+g(b)+sum((2 if j%2==0 else 4)*g(a+j*h) for j in range(1,n)))*h/3

def loss_sine(p,r,cl,cr,alpha,n=10000):
    I,_=geom(p); power=p/(p-1)
    Z=32**(1/power); h=Z/n
    # v=z^(p/(p-1)) cancels the endpoint weak singularity.
    def k(z):
        if z==0:return power
        v=z**power
        return power*exp(-v/p)*(v/(-expm1(-v)))**(1/p)
    def loss(d,v):
        yy1=(.5+alpha/p-d)%1-.5
        yy2=(.5+alpha/p+d)%1-.5
        C1=cl if yy1<0 else cr;C2=cl if yy2<0 else cr
        return exp(-v)*(-expm1(-p*C1*abs(yy1)**r)-expm1(-p*C2*abs(yy2)**r))
    old=0.; dh=0.; H0=k(0.); S=H0*loss(0.,0.)
    for j in range(1,n+1):
        z=j*h; H1=k(z)
        dh+=h*(H0+4*k(z-h/2)+H1)/6
        val=H1*loss(dh/(2*p*I),z**power)
        S+=(1 if j==n else 2 if j%2==0 else 4)*val
        H0=H1
    return S*h/(6*I)

def cusp_tent(p,a,cl,cr):
    # scaled displacement z=p(y-1/2), integrating the explicit sign-row input.
    def g(z):
        c=cl if z<0 else cr
        return exp(-c*abs(z))*anti_rad(.5+z/p,.5+a/p)**p
    return sim(g,-35,0,10000)+sim(g,0,35,10000)

def steep_tent(p,cl,cr):
    # r=1/2: v=p*sqrt(|y-1/2|); expression already multiplied by p^2.
    def g(v):
        q=1-2*(v/p)**2
        return 2*v*(exp(-cl*v)+exp(-cr*v))*q**p
    return sim(g,0,40,16000)

def replay():
    # Exact discrete algebra behind the signed cancellation/antiperiodic primitive.
    rng=Random(457); cancels=0
    for n in range(2,18):
        for _ in range(12):
            f=[F(rng.randrange(-9,10),7) for i in range(n)]
            y=rng.randrange(n); z=rng.randrange(y,n+1)
            g=lambda i:(2*sum(f[:i])-sum(f))/n
            assert g(0)==-g(n)
            assert (g(y)+g(z))/2==(sum(f[:y])-sum(f[z:]))/n
            cancels+=1
    assert abs(geom(2)[1]-(2/pi)**2)<1e-15
    # Asymmetric quadratic: C_left=3, C_right=1.
    lo=0.;hi=1.
    for _ in range(55):
        x=(lo+hi)/2
        if x*exp(2*x)<.5:lo=x
        else:hi=x
    shift=(lo+hi)/2
    C=shift*shift+.5+.5*exp(-2*shift)
    smooth=0
    for p in [64,128,256,512,1024,4096]:
        v=p*loss_sine(p,2.,3.,1.,shift)
        assert abs(v-C)<30/p
        smooth+=1
        print(f"smooth p={p:4d}  normalized loss={v:.9f} expected={C:.9f}")
    # Asymmetric cusp: optimum peak shift log(6/5), coefficient 5/9.
    a=log(1.2); cusp=0
    for p in [160,320,640,1280,2560]:
        w=cusp_tent(p,a,3,1)
        s=(1-loss_sine(p,1.,3.,1.,a))*p*geom(p)[1]
        assert abs(w-5/9)<10/p and abs(s-5/9)<20/p
        cusp+=1
    steep=0
    for p in [80,160,320,1280]:
        z=steep_tent(p,1,2)
        assert abs(z-2.5)<50/p
        steep+=1
    print("PASS:",cancels,"exact signed cancellation controls;",smooth,"smooth,",cusp,"cusp,",steep,"steep profile controls.")
    print("asymmetric quadratic shift:",shift,"loss:",C,"asymmetric cusp shift:",a,"factor:",F(5,9))
if __name__=="__main__":replay()
