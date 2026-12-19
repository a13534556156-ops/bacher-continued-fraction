"""Author replay for Tanwei #453, standard Python 3."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product
from math import comb, factorial
from random import Random

def dec(f):
    return Decimal(f.numerator)/Decimal(f.denominator) if isinstance(f,F) else Decimal(f)
def pden(r,inv):
    q=1-r
    return r*q/(r**inv+q**inv)**3
def sv(i,j,z):
    if i+j==1: return Decimal(i-j)
    if i+j==2 and j==0:return z
    if i+j==2 and i==0:return -z
    return Decimal(0)
def fixed_poisson(t,z):
    # Independent +/- marked Poisson counts, evaluated only at contributing cells.
    w=(-t).exp(); D=E=Decimal(0)
    for i in range(3):
        for j in range(3-i):
            p=w*(t/2)**(i+j)/factorial(i)/factorial(j)
            h=sv(i,j,z)
            D+=p*h**4
            E+=t*p*((sv(i+1,j,z)-h)**4+(sv(i,j+1,z)-h)**4)/2
    return D,E
def fixed_bernoulli(n,t,z):
    # n even, half of labels + and half -. Energy normalized u_i=1/n, p=4.
    q=t/n; m=n//2; D=E=Decimal(0)
    binp=lambda k,j: Decimal(comb(k,j))*q**j*(1-q)**(k-j) if 0<=j<=k else 0
    for i in range(3):
        for j in range(3-i):
            h=sv(i,j,z)
            D+=binp(m,i)*binp(m,j)*h**4
            E+=n*n*(q*(1-q))**2*(binp(m-1,i)*binp(m,j)*(sv(i+1,j,z)-h)**4+
                                    binp(m,i)*binp(m-1,j)*(sv(i,j+1,z)-h)**4)/2
    return D,E

def replay():
    rng=Random(453); weighted=0; incoming=0
    # Rational occupancy couplings: sum under product Bernoulli, with exact u=r/R.
    for n in range(1,8):
        for it in range(14):
            r=[F(1+rng.randrange(7),20+it) for j in range(n)]
            R=sum(r); f={x:F(rng.randrange(-10,11),3) for x in product((0,1),repeat=n)}
            parts=[]
            for i in range(n):
                a=F(0)
                for xx in product((0,1),repeat=n):
                    if xx[i]: continue
                    w=F(1)
                    for j,z in enumerate(xx):
                        if j!=i:w*=r[j] if z else (1-r[j])
                    y=xx[:i]+(1,)+xx[i+1:]
                    a+=w*(f[y]-f[xx])**4
                parts.append(a)
            c=R*sum(x*(1-x)**2*v for x,v in zip(r,parts))
            with localcontext() as ctx:
                ctx.prec=60
                A=Decimal(0); B=Decimal(0)
                for x,v in zip(r,parts):
                    q=1-dec(x); h=-q.ln()
                    A+=h*q*dec(v)
                    B+=(dec(x)/h)*q*h*q*dec(v)
                assert abs(dec(c)-dec(R)*B)<Decimal("1e-48")
                assert (1-dec(max(r)))**2*dec(R)*A<=dec(c)+Decimal("1e-48")
                assert dec(c)<=dec(R)*A+Decimal("1e-48")
            weighted+=1

    # Exact weighted counts with the common factor exp(-t) removed.
    for _ in range(160):
        M=2+rng.randrange(9); t=F(rng.randrange(1,27),20)
        a=[F(0)]+[F(rng.randrange(-10,11),5) for j in range(M)]+[F(0)]
        w=[t**k/factorial(k) for k in range(M+2)]
        D=sum(q*x**4 for q,x in zip(w,a))
        A=sum(k*w[k]*(a[k]-a[k-1])**4 for k in range(1,M+2))
        K=sum(k*w[k]*a[k]**4 for k in range(M+2))
        assert K<=8*(t*D+A)
        incoming+=1

    with localcontext() as ctx:
        ctx.prec=65
        inv=Decimal(1)/3
        v=Decimal(2)**(-inv); z=1/(1-v)
        C=z**3; coeff=(C-2)/4
        th=Decimal(1)
        # An exact symbolic identity reduced to a high precision algebraic check.
        assert abs(z**4-2*(z-1)**4-C)<Decimal("1e-55")
        marks=0; counts=0
        for t in [Decimal(1)/10**k for k in range(3,13)]:
            D,A=fixed_poisson(t,z)
            assert 0<A/D<1
            assert abs((1-A/D)/t-coeff)<100000*t
            marks+=1
            q=t*(-t).exp(); J=pden(q,inv); carry=t*(-t).exp()*(1+t)
            qtest=(carry/J-1)/(t**inv)
            assert abs(qtest-3)<20*t**inv
            counts+=1
        seq=0
        for t in map(Decimal,["0.015","0.05","0.12","0.3"]):
            D,A=fixed_poisson(t,z)
            old=None
            for n in [16,32,64,128,256,512,2048]:
                d,e=fixed_bernoulli(n,t,z)
                err=abs(e/d-t*A/D)
                if old is not None: assert err<old
                old=err; seq+=1
            assert old<Decimal("0.001")
        print("PASS:",weighted,"exact occupancy ratios,",incoming,"exact count-tail controls;")
        print(seq,"finite-to-Poisson trial limits,",marks,"marked and",counts,"count-only small intensity ratios")
        print("p=4 marked linear deficit coefficient:",str(coeff)[:22],"; count-only coefficient: 3")
if __name__=="__main__":replay()
