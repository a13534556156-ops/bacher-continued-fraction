"""Tanwei #454 author replay. Standard Python 3."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import comb, factorial, log, sqrt, exp
from itertools import product
from random import Random

def dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator) if isinstance(x,F) else Decimal(x)

def poly_mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def powp(a,k):
    c=[F(1)]
    for i in range(k):c=poly_mul(c,a)
    return c

def mom_cumulant(t,K=12):
    # Integer time increments of symmetric marked Poisson: cumulants t at even orders.
    m=[F(1)]
    for k in range(1,K+1):
        m.append(t*sum(comb(k-1,j-1)*m[k-j] for j in range(2,k+1,2)))
    return m

def integ(P,M): return sum(x*M[k] for k,x in enumerate(P))
def variance_intensity_trial(t):
    d=F(1,20); m=mom_cumulant(t); h=[F(0),1-3*d,F(0),d/t]
    D=[sum(h[j]*comb(j,k) for j in range(k+1,len(h))) for k in range(len(h)-1)]
    return t*t*integ(powp(D,4),m)/integ(powp(h,4),m)

def poisson_phi(t,r,f):
    # f is constant after its last supplied count. Tail probability retained exactly up to Decimal.
    probs=[(-t).exp()]
    for k in range(1,len(f)-1):probs.append(probs[-1]*t/k)
    probs.append(1-sum(probs))
    m=sum(w*v for w,v in zip(probs,f))
    En=sum(w*v**r for w,v in zip(probs,f))-m**r
    Br=t*sum(w*(b**r-a**r-r*a**(r-1)*(b-a)) for w,a,b in zip(probs,f,f[1:]))
    return En,Br

def replay():
    rng=Random(454)
    edges=0; close=0
    with localcontext() as ctx:
        ctx.prec=60
        p=Decimal(4)
        for i in range(240):
            r=1+Decimal(1+(i%80))/80
            a=dec(F(rng.randrange(1,20),7))
            v=dec(F(rng.randrange(1,20),40))
            b=max(Decimal(0),a+(-1 if i%2 else 1)*v)
            B=b**p-a**p-r*a**(p*(r-1)/r)*(b**(p/r)-a**(p/r))
            assert B>=-Decimal("1e-54")
            assert B<=200*((r-1)*a*a*(b-a)**2+(b-a)**4)
            h=Decimal('0.000001')
            B0=(1+h)**p-1-r*((1+h)**(p/r)-1)
            assert abs(B0/h**2-p*p*(1-1/r)/2)<Decimal(".0001")
            edges+=1
        for i in range(96):
            t=dec(F(1+i%19,2));r=1+dec(F(1+i%6,6))
            f=[dec(F(rng.randrange(0,12),5)) for _ in range(3+i%9)]
            En,Br=poisson_phi(t,r,f)
            assert En>=-Decimal("1e-50") and En<=Br+Decimal("1e-50")
            close+=1
        # The log-window is genuinely removed: m=j/n, n=2**(j*j), u=1/n.
        old=[]
        for j in [4,8,16,32,64]:
            a=Decimal(1)/j
            bound=a*(1+Decimal(j*j)*Decimal(2).ln()-Decimal(j).ln())
            old.append(bound)
        assert all(old[i+1]>old[i] for i in range(len(old)-1))
        assert old[-1]>40

    limit=F(56335,200517); prev=None; trial=0
    for t in map(F,[2,4,8,16,32,64,128,256,512,1024,4096,16384]):
        z=variance_intensity_trial(t)
        if prev is not None: assert abs(z-limit)<prev
        prev=abs(z-limit); trial+=1
    assert prev<F(1,10000)

    # Exact occupancy gradient mass and vanishing relative normalized p jump.
    fact=0
    with localcontext() as ctx:
        ctx.prec=62
        for t in map(Decimal,["0.03","0.4","2","7","70"]):
            for n in [9,30,100,300,3000]:
                r=1-(-t/n).exp()
                bv=r*(1-r)
                add=t*(1-r)/n
                assert 0<bv<=add
                assert add-bv<2*(t/n)**2
                fact+=1

    print("PASS:",edges,"power-Bregman checks;",close,"Poisson Phi-entropy checks;")
    print(fact,"occupancy gradient scalings;",trial,"exact high-intensity p=4 trial ratios;")
    print("One complete sharp-limit control:",variance_intensity_trial(F(16384)),
          "->",limit,"(trial ratios, not the sharp constant)")
if __name__=="__main__":replay()
