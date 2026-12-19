"""Author replay for Tanwei #452. Standard library, exact except declared scalar checks."""
from fractions import Fraction as F
from itertools import product
from math import comb, exp, pi, log, sqrt
from statistics import NormalDist
from random import Random

def mk(d): return [F(0)]*(d+1)
def mul(a,b):
    z=mk(len(a)+len(b)-2)
    for i,x in enumerate(a):
        for j,y in enumerate(b): z[i+j]+=x*y
    return z
def powp(a,k):
    P=[F(1)]
    for _ in range(k): P=mul(P,a)
    return P
def val(a,x): return sum(c*x**j for j,c in enumerate(a))
def integ(a,M): return sum(x*M[j] for j,x in enumerate(a))
def local(theta,a,d):
    return [sum(q*(a*x)**j for x,q in theta) for j in range(d+1)]
def moments(P,J,d):
    M=[F(1)]+[F(0)]*d
    for theta,a in zip(P,J):
        L=local(theta,a,d)
        M=[sum(comb(j,k)*M[k]*L[j-k] for k in range(j+1)) for j in range(d+1)]
    return M
def deduce(T,L):
    M=[]
    for j,x in enumerate(T):
        M.append(x-sum(comb(j,k)*M[k]*L[j-k] for k in range(j)))
    return M
def convolve_value(H,L):
    return [sum(H[j]*comb(j,i)*L[j-i] for j in range(i,len(H))) for i in range(len(H))]
def shift(ctrl):
    return [(x,p) for x,p in ctrl]
def neg(ctrl):
    return [(-x,p) for x,p in ctrl]

def polynomial_trial(P,J,e=F(1,20)):
    A=sum(j*j for j in J); H=[F(0),1-3*e,F(0),e/A]; M=moments(P,J,12)
    E=F(0)
    for theta,a in zip(P,J):
        L=local(theta,a,12); R=deduce(M,L)
        avg=convolve_value(H,L)
        av2=convolve_value(mul(H,H),L)
        var=[x-y for x,y in zip(av2,mul(avg,avg))]
        E+=A/a**2*integ(mul(var,var),R)
    return E,integ(powp(H,4),M),H
def brute(P,J,H):
    A=sum(j*j for j in J); n=len(P); E=M4=F(0)
    for C in product(*P):
        s=sum(j*x for j,(x,_) in zip(J,C)); w=F(1)
        for x,q in C: w*=q
        f=val(H,s); M4+=w*f**4
        for i,(q,a,(x,_)) in enumerate(zip(P,J,C)):
            v=[(val(H,s+a*(z-x)),p) for z,p in q]
            m=sum(u*p for u,p in v)
            v2=sum(p*(u-m)**2 for u,p in v)
            E+=w*A/a**2*v2*v2
    return E,M4

def normprofile(u):
    if u<=0 or u>=1:return 0.
    z=NormalDist().inv_cdf(float(u))
    return exp(-z*z/2)/sqrt(2*pi)

def local_check():
    C=-( -NormalDist().inv_cdf(.25))/normprofile(.25)**2
    assert C<0
    for e in [1/100,1/200,1/400,1/800]:
        z0=.25-3*e;z1=.25+e;var=3*e*e
        err=.25*sqrt(normprofile(z0)**2+var)+.75*sqrt(normprofile(z1)**2+var)-normprofile(.25)
        assert err<0 and abs(err/e**3-C)<.15*abs(C)
    return C

def replay():
    rng=Random(452)
    base=[
        [(F(-1,2),F(4,5)),(F(2),F(1,5))],
        [(F(-3,4),F(16,25)),(F(4,3),F(9,25))],
        [(F(-2),F(1,8)),(F(0),F(3,4)),(F(2),F(1,8))]
    ]
    check=0
    for k in range(1,4):
        for _ in range(6):
            P=[];J=[]
            for i in range(k):
                t=rng.choice(base);a=F(rng.randrange(1,7),rng.randrange(1,4))
                P.extend([t,neg(t)]);J.extend([a,a])
            for theta in P:
                L=local(theta,F(1),2);assert L==[1,0,1]
            E,W,H=polynomial_trial(P,J)
            assert brute(P,J,H)==(E,W)
            check+=1
    dim=0; limit=F(56335,200517); prev=None
    for n in [2,4,8,16,32,64,128,256]:
        P=[base[0],neg(base[0]),base[1],neg(base[1]),base[2],base[2]]*(n//2)
        J=[F(1)]*len(P)
        E,W,H=polynomial_trial(P,J)
        if n>=16:
            assert E/W<F(1,3)
            if prev is not None: assert abs(E/W-limit)<abs(prev-limit)
            prev=E/W
        dim+=1
    assert abs(prev-limit)<F(1,2000)
    ent=0
    for i in range(240):
        n=2+i%6
        W=[F(rng.randrange(1,100)) if j else F(1,1000+i) for j in range(n)]
        S=sum(W); w=[x/S for x in W]; m=min(w)
        h=[F(rng.randrange(-15,16),5) for _ in range(n)]
        mean=sum(x*q for x,q in zip(h,w)); sig2=sum(q*(x-mean)**2 for x,q in zip(h,w))
        pair4=sum(r*s*(x-y)**4 for x,r in zip(h,w) for y,s in zip(h,w))
        assert pair4<=16*sig2**2/m
        U=sum(q*x**4 for q,x in zip(w,h))
        E=(sum(float(q*x**4)*log(float(x**4/U)) for q,x in zip(w,h) if x) if U else 0)
        tail4=sum(q*(x-mean)**4 for q,x in zip(w,h))
        RHS=sum(q*x*x for q,x in zip(w,h))*sig2+float(tail4)*(1-log(float(m)))
        assert -1e-12<=E<=100*float(RHS)+1e-12
        ent+=1
    # Exact 3-state macro example: simultaneous increasing pairing loses.
    def cost(x,y):
        a,b,c=F(1,10),F(1,10),F(4,5)
        return (a*x*x+b*y*y-(a*x+b*y)**2)**2
    com=(cost(1,1)+cost(2,2))/2; anti=(cost(1,2)+cost(2,1))/2
    assert com==F(136,625) and anti==F(1681,10000) and com-anti==F(99,2000)
    # Rare-axis trial envelope at p=4: center-independent bound J>=r/16.
    for n in [5,20,100,500]:
        r=F(1,n**3);u=F(1,n); E=(r*(1-r))**2/u
        assert 16*E/r<F(16,n*n)
    coeff=local_check()
    print("PASS:",check,"exact finite product enumerations;",dim,"nonfair dimensions through",len(P),";")
    print(ent,"variance/entropy input checks; 4 rare-axis checks;")
    print("Local asymmetric cubic coefficient:",coeff,"; macro counterexample difference:",com-anti)
if __name__=="__main__":replay()
