"""Tanwei #455 numerical/interval author replay. Python 3, standard library."""
from fractions import Fraction as F
from math import exp, expm1, log, sqrt, pi, factorial, erfc

def Bq(q,y):
    a=q*y*y/2; t=1.; S=t
    for k in range(1,180):
        t*=a/k
        v=t/(2*k+1); S+=v
        if v<2e-16*S and k>a: break
    return y*S

def Aq(q,y): return exp(-q*y*y/2)*Bq(q,y)
def yroot():
    lo=1.;hi=2.
    for _ in range(60):
        m=(lo+hi)/2
        if m*Aq(1.,m)<1: lo=m
        else: hi=m
    return (lo+hi)/2
def exact_sign(y):
    # y A_1(y)-1 has same sign as y^2 sum z^i /[(2i+1)i!] - exp(z).
    z=y*y/2; N=50
    t1=sum(z**i/(factorial(i)*(2*i+1)) for i in range(N))
    t2=sum(z**i/factorial(i) for i in range(N))
    # Positive series, both tails bounded by twice the first omitted term.
    tail=2*z**N/factorial(N)
    lo=y*y*t1-t2-tail; hi=y*y*(t1+tail)-t2
    return 1 if lo>0 else -1 if hi<0 else 0

def f(z):
    s=erfc(z/sqrt(2))/2
    return -s*log(s) if 0<s<1 else 0
def simpson(g,a,b,n):
    h=(b-a)/n
    return (g(a)+g(b)+sum((2 if i%2==0 else 4)*g(a+i*h) for i in range(1,n)))*h/3

def rows(p,y0,H=0.0125,R=8):
    q=p/(p-1); J=round(R/H); logs=[]; L=[]
    B0=Bq(q,y0)
    for j in range(-J,J+1):
        y=y0+j*H/sqrt(p)
        if y<=0: continue
        l=Bq(q,y)/B0
        z=(p-1)*log(Aq(q,y)*y0)
        if j in (-J,J):z-=log(2)
        logs.append(z); L.append(l)
    top=max(logs); eps=[exp(x-top) for x in logs]
    S=sum(eps); omega=[x/S for x in eps]
    norm=exp(top)*S*H/sqrt(p)
    return L,omega,norm

def norm_replay(p,L,w):
    # With discrete output quadrature each row is uniform on [0,L_j].
    # Input densities may be taken constant on all intervals between row endpoints.
    d=[L[0]]+[b-a for a,b in zip(L,L[1:])]
    s=0.; M=[]
    for z,v in reversed(list(zip(L,w))):
        s+=v/z; M.append(s)
    M=M[::-1]
    ent=-sum(v*log(l) for v,l in zip(w,L))-sum(h*x*log(x) for h,x in zip(d,M))
    a=1/p; q=1/(1-a); density=M[:]
    low=0.; high=1.
    for _ in range(32):
        b=0.; h=[]
        for u,v,l in zip(d,density,L):
            b+=u*v**a
            h.append(b*l**(a-1))
        V=sum(v*x**p for v,x in zip(w,h))
        g=0.; C=[]
        for v,x,l in reversed(list(zip(w,h,L))):
            g+=v*x**(p-1)*l**(a-1)
            C.append(g)
        C=C[::-1]
        # The row functional as function of density is homogeneous concave.
        # A supporting gradient bounds the optimum of this discrete quadrature.
        grad=max(v*x**(a-1) for v,x in zip(C,density))
        low=max(low,V);high=min(high,grad)
        new=[x**q for x in C]; total=sum(u*v for u,v in zip(d,new)); density=[x/total for x in new]
    assert low<=high+3e-10 and high-low<0.0003
    return ent,(high+low)/2,high-low,density

def replay():
    y=yroot()
    assert exact_sign(F("1.3069297277"))==-1 and exact_sign(F("1.3069297279"))==1
    c=simpson(f,-12,12,20000)
    assert abs(c-simpson(f,-11,11,10000))<1e-9
    def alternate(z):
        phi=exp(-z*z/2)/sqrt(2*pi)
        return phi*phi/(erfc(z/sqrt(2))/2)
    assert abs(c-simpson(alternate,-12,12,20000))<1e-9
    print("Dawson maximizer:",format(y,'.12f')," entropy integral:",format(c,'.12f')," coefficient:",format(y*c,'.12f'))
    prev=(10.,10.)
    for p in [96,192,384,768,1536,3072,6144,12288]:
        L,w,U=rows(p,y)
        I,V,gap,density=norm_replay(p,L,w)
        col=(sqrt(p)*I,sqrt(p)*(1-V))
        assert col[0]>0 and col[1]>0
        prev=(abs(col[0]-y*c),abs(col[1]-y*c))
        leading=sqrt(2*pi/(p*exp(1)))
        assert abs(U/leading-1)<4/p
        print(f"p={p:5d} row={U/leading:.9f} info={col[0]:.8f} normloss={col[1]:.8f} discrete-gap={gap:.2e}")
    assert max(prev)<.02
    from bisect import bisect_left
    for z in [-1.5,-.5,0,.5,1.5]:
        x=1+y*z/sqrt(p)
        assert abs(density[bisect_left(L,x)]-erfc(z/sqrt(2))/2)<.015
if __name__=="__main__":replay()
