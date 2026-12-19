"""Tanwei #459 author replay, Python standard library."""
from math import exp, log, sqrt, pi, erf, gamma
from random import Random

def sim(f,a,b,n=1600):
    h=(b-a)/n
    return h/3*(f(a)+f(b)+sum((2 if i%2==0 else 4)*f(a+i*h) for i in range(1,n)))

def H(t):return -t*log(t)-(1-t)*log(1-t) if 0<t<1 else 0.
def eta(ci,co):
    I=-(log(2)+1)/4;O=(log(2)-1)/4
    return ci*I+co*O+(ci*log(ci)+co*log(co))/2

def trial(p,delta):
    R=sqrt(.5); Z=0;U=0; profile=[]
    for ci,co,v in [(1.5,.5,4),(.5,1.5,8)]:
        b=sqrt(v*ci/2); q=p/(p-1)
        m=2/(2+1/p)*(co+(ci-co)*R**(2+1/p))
        z=m**p*sqrt(2*pi/(p*v))*erf(delta*sqrt(p*v/2))
        def row(y):
            t=ci*R; d=b*y
            L=((t+d)**(q+1)+(t-d)**(q+1))/(ci*(q+1))+2*co**q*(1-R**(q+1))/(q+1)
            return exp(-v*p*y*y/2+(p-1)*log(L))
        u=sim(row,-delta,delta)
        Z+=z;U+=u;profile.append(z)
    return Z,U,profile

def row(f,P,A,p):
    q=p/(p-1)
    return sum(a*(sum(r**(1/q)*x for r,x in zip(R,f)))**p for R,a in zip(P,A))

def dual_opt(P,A,p):
    q=p/(p-1); n=len(P[0]); K=len(P)
    f=[n**(-1/p)]*n; upper=sum(A)
    for _ in range(120):
        h=[sum(r**(1/q)*x for r,x in zip(R,f)) for R in P]
        g=[sum(a*r[j]**(1/q)*v**(p-1) for r,a,v in zip(P,A,h)) for j in range(n)]
        upper=min(upper,max(g[j]/f[j]**(p-1) for j in range(n)))
        v=[z**(1/(p-1)) for z in g];S=sum(w**p for w in v)**(1/p)
        nf=[z/S for z in v]
        if max(abs(x-y) for x,y in zip(f,nf))<1e-14:break
        f=nf
    val=row(f,P,A,p)
    assert val<=upper+1e-9 and upper-val<1e-6
    return val,[x**p for x in f]

def test_random():
    rng=Random(459);z=0
    for _ in range(24):
        P=[]
        for i in range(3):
            f=[1+rng.randrange(17) for _ in range(4)]
            P.append([x/sum(f) for x in f])
        A=[.5+rng.random() for _ in range(3)];tot=sum(A)
        best=0
        for i in range(201):
            for j in range(201-i):
                v=[i/200,j/200,1-(i+j)/200]
                w=[sum(v[t]*P[t][s] for t in range(3)) for s in range(4)]
                D=sum(x*log(x/(a/tot)) for x,a in zip(v,A) if x)
                I=sum(v[t]*sum(r*log(r/h) for r,h in zip(P[t],w)) for t in range(3))
                best=max(best,tot*exp(-D-I))
        actual,_=dual_opt(P,A,4096)
        assert abs(actual-best)<.0006
        z+=1
    return z

def replay():
    A=exp(eta(1.5,.5))/2
    assert abs(A-exp(eta(.5,1.5))/sqrt(8))<1e-14
    theta=4/3**.75
    expected=sqrt(2*pi)*A*theta
    unweighted=gamma(.25)/2*sum(exp(eta(c,2-c))*(8/v**2)**.25 for c,v in [(1.5,4),(.5,8)])
    for p in [256,1024,4096,16384,65536,262144]:
        b,u,z=trial(p,.12)
        if p>=16384:
            assert abs(u*p**.25/unweighted-1)<.07
        ratio=b*sqrt(p)/expected
        assert abs(ratio-1)<10/p
        print(f"flat p={p:g}: joint trial={b*sqrt(p):.8f}  target={expected:.8f}  row ratio={u*p**.25/unweighted:.7f}")
    B=[(.75,.25),(.25,.75)]
    for p in [64,256,1024,4096]:
        v,w=dual_opt(B,[1.,1.],p)
        vv=2*(sum(x**(1-1/p)*.5**(1/p) for x in B[0]))**p
        assert abs(v-vv)<1e-10 and max(abs(x-.5) for x in w)<1e-10
        assert abs(v-theta)<2/p
    print("PASS: 6 dual critical-rank checks; 4 exact symmetry-factor checks;",
          test_random(),"finite row-entropy quadratures; effective symmetric count",theta)
if __name__=="__main__":replay()
