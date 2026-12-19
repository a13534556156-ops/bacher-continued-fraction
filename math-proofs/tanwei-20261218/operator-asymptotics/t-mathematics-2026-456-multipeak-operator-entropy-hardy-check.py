"""Tanwei #456 author replay. Standard Python 3. Integral/truncated matrix controls."""
from math import exp, expm1, log, log1p, sqrt, pi, e, atan, tan, cos, inf
from fractions import Fraction as F

def e2(x):
    if abs(x)>1e-3:return expm1(x)-x
    z=x*x/2; S=z
    for k in range(3,12):
        z*=x/k; S+=z
    return S

def adaptive(f,a,b,err=1e-10):
    def sim(a,b,fa,fm,fb):return (b-a)*(fa+4*fm+fb)/6
    def aux(a,b,fa,fm,fb,S,eps,k):
        m=(a+b)/2; l=f((a+m)/2);r=f((m+b)/2)
        L=sim(a,m,fa,l,fm);R=sim(m,b,fm,r,fb)
        if k==0 or abs(L+R-S)<15*eps:return L+R+(L+R-S)/15
        return aux(a,m,fa,l,fm,L,eps/2,k-1)+aux(m,b,fm,r,fb,R,eps/2,k-1)
    fa,fm,fb=f(a),f((a+b)/2),f(b)
    return aux(a,b,fa,fm,fb,sim(a,b,fa,fm,fb),err,24)

def spec(N):
    if N==inf:return 1.,e,e,1.
    x=N*log1p(1/N)
    return x,exp(x),exp((N+1)*log1p(1/N)),N/(N+1)

def hardy_ell(L,N):
    if L<=0:return 0.
    x0,y0,cap,k=spec(N)
    delta=(cap-L)/(cap*L)
    if delta<=0:return inf
    R=35; c=sqrt(delta)
    # Quadratic rescaling avoids cancellation near the diagonal double root.
    def f(a):
        h=c*tan(a); x=x0+h
        d=k*(e2(h)+(N*e2(-h/N) if N!=inf else 0))+delta*exp(x)
        return c/(cos(a)**2*d)
    lo=atan(-x0/c);hi=atan((R-x0)/c)
    return adaptive(f,lo,0)+adaptive(f,0,hi)+L*exp(-R)

def hardy_norm(ell,N):
    lo=0.;hi=spec(N)[2]
    for _ in range(52):
        m=(lo+hi)/2
        if hardy_ell(m,N)>ell:hi=m
        else:lo=m
    return (lo+hi)/2

def row_factors(p,n=3000):
    Y=[.5+2*(i+.5)/n for i in range(n)]
    w0=[exp(-p*4**(1-y)*(y-1)**2*(y-2)**2)/y for y in Y]
    total=sum(w0); w=[v/total for v in w0]
    d=[Y[0]]+[y-x for x,y in zip(Y,Y[1:])]
    s=0.; W=[]
    for y,v in reversed(list(zip(Y,w))):
        s+=v/y;W.append(s)
    W=W[::-1]
    a=1/p;q=1/(1-a)
    best=0.;upper=1.
    for _ in range(20):
        z=0.; g=[]
        for h,u,y in zip(d,W,Y):
            z+=h*u**a;g.append(z*y**(a-1))
        obj=sum(v*x**p for v,x in zip(w,g)); best=max(best,obj)
        s=0.;C=[]
        for v,x,y in reversed(list(zip(w,g,Y))):
            s+=v*x**(p-1)*y**(a-1);C.append(s)
        C=C[::-1]
        upper=min(upper,max(u**(a-1)*v for u,v in zip(W,C)))
        Q=[x**q for x in C];S=sum(x*h for x,h in zip(Q,d));W=[x/S for x in Q]
    assert best<=upper+1e-8 and upper-best<1e-6
    outw=[v*x**p for v,x in zip(w,g)]
    upper_peak=sum(q for q,y in zip(outw,Y) if y>1.5)/obj
    return best*total*2/n*sqrt(p/pi),upper_peak,upper-best

def replay():
    phi=(1+sqrt(5))/2
    h=1/(1+phi/2)
    # Exact two-uniform case also has algebraic polynomial z^2=z+1.
    assert abs(phi**2-phi-1)<3e-16
    rows=0
    for p in (128,256,512,1024,2048,4096,8192):
        a,b,err=row_factors(p)
        print(f"two peaks p={p:4d}: normalized={a:.7f}   peak2={b:.7f}   discrete width={err:.1e}")
        rows+=1
    assert abs(a-phi)<.009 and abs(b-h)<.002
    hard=0
    for ell in [.04,.1,.5,1,2,4,9,20]:
        L=hardy_norm(ell,inf)
        assert 0<L<min(e,ell)
        prev=10.
        for p in [3,5,12,32,128,512]:
            z=hardy_norm(ell,p-1)
            assert L<z<min(spec(p-1)[2],ell) and z<prev
            prev=z; hard+=1
        assert abs(z-L)<.009
    for ell in [15,30,60,120,240]:
        z=hardy_norm(ell,inf)
        if ell==240: assert abs((e-z)*ell*ell/(2*pi*pi*e)-1)<.045
    end=0
    for c in [1.,2.,4.]:
        pred=.5-2*pi*pi/c**2
        old=100.
        for p in [200,1000,5000,25000]:
            L=hardy_norm(c*sqrt(p),p-1); val=p*(L/e-1)
            assert abs(val-pred)<old
            old=abs(val-pred);end+=1
        print(f"joint ell/sqrt(p)={c}: scaled={val:.7f}, limit={pred:.7f}")
    print("PASS:",rows,"two-peak quadratures;",hard,"finite Hardy inverse values;",end,"joint-hardyness tests.")
if __name__=="__main__":replay()
