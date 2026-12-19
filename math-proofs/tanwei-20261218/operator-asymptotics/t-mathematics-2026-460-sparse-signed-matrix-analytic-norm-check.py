"""Tanwei #460 author replay. Python 3 standard library."""
from math import exp, log, log1p, sqrt, cos, pi
from fractions import Fraction as F
from itertools import product
from random import Random

def incompat(A,s):
    return [i for i,row in enumerate(A)
            if sum(abs(x) for x in row)==1 and len({int(x>0)==(z>0) for x,z in zip(row,s) if x})==1]

def logmean(r,w,t):
    a=[log(v) for v in w]
    d=sum(x*v for x,v in zip(r,a))
    if t==0:return d
    return d+log1p(sum(x*(exp(t*(v-d))-1) for x,v in zip(r,a)))/t

def positive_norm(R,p,n=1200):
    cols=len(R[0]);a=1/p
    w=[1/cols]*cols;upper=float("inf")
    for it in range(n):
        h=[sum(x*u**a for x,u in zip(r,w)) for r in R]
        V=sum(x**p for x in h)
        G=[sum(r[i]*z**(p-1) for r,z in zip(R,h)) for i in range(cols)]
        diff=max(G[i]*w[i]**(a-1) for i in range(cols))-V
        if diff<1e-12:break
        g=[x**(1/(1-a)) for x in G];S=sum(g);w=[x/S for x in g]
    return V,max(V,V+diff)

def random_check():
    rng=Random(460); count=0
    for h in range(32):
        m=2+h%4;n=2+h%4;p=5+h%12
        A=[[F(rng.randrange(-5,6),13) for j in range(n)] for i in range(m)]
        M=max(sum(map(abs,r)) for r in A)
        A=[[x/M for x in r] for r in A]
        ds=[abs(x) for r in A for x in r if x]
        ds.extend(1-sum(map(abs,r)) for r in A if sum(map(abs,r))<1)
        delta=min(ds); candidates=[]
        for s in product((-1,1),repeat=n):
            rows=incompat(A,s)
            if not rows:continue
            ids=[i for i in range(n) if any(A[j][i] for j in rows)]
            R=[[float(abs(A[j][i])) for i in ids] for j in rows]
            candidates.append(positive_norm(R,p)[1])
        ub=max(candidates)+m*float(1-delta)**p
        for _ in range(20):
            v=[F(rng.randrange(-8,9),3) for j in range(n)]
            if not any(v):continue
            y=[sum(x*z for x,z in zip(r,v)) for r in A]
            exact=sum(abs(x)**p for x in y)/sum(abs(x)**p for x in v)
            assert float(exact)<=ub+1e-8
            count+=1
    return count

def golden(fn):
    a=.0001;b=.9999;s=(sqrt(5)-1)/2
    x=b-s*(b-a);y=a+s*(b-a)
    for _ in range(70):
        if fn(x)>fn(y):b=y;y=x;x=b-s*(b-a)
        else:a=x;x=y;y=a+s*(b-a)
    return (a+b)/2

def expansion():
    R=[.8,.4,.2]
    def F(w,t):return sum(exp(logmean((r,1-r),(w,1-w),t)) for r in R)
    def grad(w):
        return sum((w**r*(1-w)**(1-r))*(r/w-(1-r)/(1-w)) for r in R)
    lo=1e-5;hi=1-lo
    for _ in range(64):
        mid=(lo+hi)/2
        if grad(mid)>0:lo=mid
        else:hi=mid
    w=(lo+hi)/2
    t0=F(w,0);L=log(w/(1-w))
    H=b=F1=C=0.
    for r in R:
        s=1-r;g=w**r*(1-w)**s;u=r/w-s/(1-w)
        u1=-r/w**2-s/(1-w)**2
        v=r*s*L**2;vd=2*r*s*L*(1/w+1/(1-w))
        k3=r*s*(1-2*r)*L**3
        H+=g*(u*u+u1);F1+=g*v/2;b+=g*(u*v+vd)/2
        C+=g*(v*v/4+k3/3)
    F2=(C-b*b/H)/2
    prev=1
    for p in [32,64,128,256,512,1024,2048]:
        t=1/p
        def dF(x):
            return sum(exp(logmean((r,1-r),(x,1-x),t))*
                       (r*x**(t-1)-(1-r)*(1-x)**(t-1))/(r*x**t+(1-r)*(1-x)**t)
                       for r in R)
        lo=1e-7;hi=1-lo
        for _ in range(64):
            o=(lo+hi)/2
            if dF(o)>0:lo=o
            else:hi=o
        z=(lo+hi)/2;N=F(z,t)
        e=abs((N-t0-t*F1)/t**2-F2)
        assert e<prev+2e-7
        prev=e
    assert abs(p*(z-w)+b/H)<1e-4
    return w,F1,F2,prev

def critical_trial():
    # Both rows have identical nonzero leading coordinate and opposite sparse corrections.
    for b in [.25,1.25,3.]:
        tail=1+exp(-2*b)
        for p in [100,400,1600]:
            d=b/p; f1=(1-exp(-sqrt(p)))**(1/p); f2=exp(-1/sqrt(p))
            score=((f1+d*f2)**p+abs(f1-d*f2)**p)/(1+d)**p
            assert abs(score-tail)<5/sqrt(p)
    # Three pairwise compatible signed rows, but not as a triple.
    A=[(F(1,2),F(0),F(-1,2)),(F(-1,2),F(1,2),F(0)),(F(0),F(-1,2),F(1,2))]
    assert max(len(incompat(A,s)) for s in product((-1,1),repeat=3))==2
    for p in [5,20,100,500]:
        b=2**(1-p)*(1+2**(-1/(p-1)))**(p-1)
        assert abs(b-1/sqrt(2))<.5/p

def ties():
    # Sum_i r_i (log_2 r_i)^j, rational by construction.
    A={2:1,4:12}; B={3:6,5:8}
    mom=lambda D,j:sum(n*F(1,2**k)*k**j for k,n in D.items())
    assert all(mom(A,j)==mom(B,j) for j in range(3))
    assert mom(B,3)-mom(A,3)==F(3,2)
    # A single-row p-th norm uses its conjugate q exactly. Fraction-free exponent is stable.
    for p in [50,100,200,400,800]:
        q=1/(p-1)
        lognorm=lambda D:(p-1)*log1p(sum(n*2**(-k)*(exp(-q*k*log(2))-1) for k,n in D.items()))
        assert abs(p*p*(lognorm(A)-lognorm(B))-(log(2)**3)/4)<2/p
    # Perron tie C4 vs K1,4: regular exact branch, star strictly increasing at 1/p.
    for p in [10,20,50,100,400]:
        star=4/2**p*(1+4**(-1/(p-1)))**(p-1)
        assert star>1 and abs(p*(star-1)-.5*log(2)**2)<2/p

if __name__=="__main__":
    checks=random_check()
    w,F1,F2,resid=expansion()
    critical_trial(); ties()
    print("PASS:",checks,"exact rational signed trials with component upper bounds")
    print("analytic branch:",w,F1,F2,"second coefficient residual",resid)
    print("9 soft-conflict trials; 4 triangle controls; second-order tie and five Perron ties")
