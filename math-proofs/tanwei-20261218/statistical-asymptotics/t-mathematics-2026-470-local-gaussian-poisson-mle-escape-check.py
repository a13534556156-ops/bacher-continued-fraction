#!/usr/bin/env python3
"""Author replay #470. Standard library; evaluates exact finite-n likelihood and occupancy."""
from cmath import exp as cexp, log as clog
from itertools import combinations
from math import exp, fsum, log, sqrt, log1p

A=((0,0,0),(1,0,0),(1,1,0),(2,0,1),(0,0,-1))
POS,NEG=1.4,.6


def pn(n,neg=NEG):
    vals=[.3,2/sqrt(n),POS/n,neg/n]
    return [1-fsum(vals)]+vals


def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))


def par(n,u):
    return [u[0]/sqrt(n),u[1]/(n**.25),u[2]]


def exact(n,p,N,u):
    r=[dot(a,par(n,u)) for a in A]
    norm=log1p(fsum(pi*(exp(s)-1) for pi,s in zip(p,r)))
    return dot(N,r)-n*norm


def limit_approx(n,p,N,u):
    z0=(N[1]-.3*n)/sqrt(n)
    z1=(N[2]-2*sqrt(n))/(n**.25)
    x,y,w=u
    nneg=n*p[-1]
    return (x*z0+y*z1-.5*(.21*x*x+2*y*y)+w*(N[3]-N[4])
            -POS*(exp(w)-1)-nneg*(exp(-w)-1))


def synthetic(n,k,l,sgn):
    p=pn(n)
    a=round(.3*n+sgn*.71*sqrt(n));b=round(2*sqrt(n)-sgn*.22*(n**.25))
    return [n-a-b-k-l,a,b,k,l]


def likelihood_check():
    tests=0
    for param in ((.4,-.7,.8),(-.5,.4,-1.),(.5,.7,0.),(0.,0.,1.2)):
        errors=[]
        for n in (1600,6400,25600,102400,409600,1638400,6553600):
            errs=[]
            for i,j,sgn in ((0,0,1),(2,1,-1),(0,3,-1),(4,0,1)):
                p=pn(n);N=synthetic(n,i,j,sgn)
                errs.append(abs(exact(n,p,N,param)-limit_approx(n,p,N,param)))
                tests+=1
            errors.append(max(errs))
        assert errors[-1]<.045 and errors[-1]<.18*errors[0],(param,errors)
    print("exact likelihood vs mixed local approximation:",tests)


def cf_check():
    # Joint characteristic functions for Z0, Z1 and the two critical counts.
    tests=0
    for x,y,w,v in ((.4,.8,.3,-.8),(.7,-.5,1.,.3),(.5,0.,.6,.2),(.2,-.3,0.,0.)):
        errors=[]
        for n in (1600,6400,25600,102400,409600,1638400,6553600):
            p=pn(n)
            ss=(0.,x/sqrt(n),y/n**.25,w,v)
            delta=sum(pj*(cexp(1j*s)-1) for pj,s in zip(p,ss))
            exact_cf=cexp(n*clog(1+delta)-1j*n*(p[1]*ss[1]+p[2]*ss[2]))
            lim=cexp(-.5*(.21*x*x+2*y*y)+POS*(cexp(1j*w)-1)+NEG*(cexp(1j*v)-1))
            errors.append(abs(exact_cf-lim))
            tests+=1
        assert errors[-1]<.011 and errors[-1]<.45*max(errors),errors
    print("joint independent Gaussian-Poisson characteristic function checks:",tests)


def gauss(A,b):
    M=[list(row)+[c] for row,c in zip(A,b)]
    n=len(M)
    for j in range(n):
        i=max(range(j,n),key=lambda i:abs(M[i][j]))
        M[j],M[i]=M[i],M[j]
        for k in range(j+1,n):
            s=M[k][j]/M[j][j]
            for l in range(j+1,n+1):
                M[k][l]-=s*M[j][l]
    x=[0.]*n
    for i in range(n-1,-1,-1):
        x[i]=(M[i][-1]-sum(M[i][j]*x[j] for j in range(i+1,n)))/M[i][i]
    return x


def fit(n,N,p):
    B=[par(n,a) for a in A]
    target=[dot(N,[s[i] for s in B]) for i in range(3)]
    u=[0.,0.,0.]
    for _ in range(100):
        r=[pi*exp(dot(a,u)) for a,pi in zip(B,p)]
        total=fsum(r); r=[x/total for x in r]
        mu=[dot(r,[s[i] for s in B]) for i in range(3)]
        g=[x-n*y for x,y in zip(target,mu)]
        H=[[n*fsum(pj*(v[i]-mu[i])*(v[j]-mu[j]) for pj,v in zip(r,B))
               for i in range(3)] for j in range(3)]
        d=gauss(H,g)
        if max(map(abs,d))<2e-11:
            return u
        tr=min(1,1/max(map(abs,d)))
        u=[x+tr*y for x,y in zip(u,d)]
    raise AssertionError("no convergence")


def mle_check():
    tests=0
    for k,l,sgn in ((0,0,1),(2,1,-1),(0,3,-1),(4,0,1)):
        errors=[]
        for n in (6400,25600,102400,409600,1638400,6553600,26214400,104857600):
            p=pn(n);N=synthetic(n,k,l,sgn)
            e=k-l
            root=(e+sqrt(e*e+4*POS*NEG))/(2*POS)
            guess=((N[1]-.3*n)/sqrt(n)/.21,(N[2]-2*sqrt(n))/n**.25/2,log(root))
            est=fit(n,N,p)
            errors.append(max(abs(v-w) for v,w in zip(est,guess)))
            tests+=1
        assert errors[-1]<.035 and errors[-1]<.20*errors[0],(k,l,errors)
    print("finite-n MLE, common+subcommon+critical channels:",tests)


def occupancy():
    # Triangle: dominant origin; two critical extreme vertices, one critical interior point.
    # MLE exists iff the interior point is seen, or both extreme vertices are seen
    # together with the origin. Use exact inclusion-exclusion and also count
    # the rare finite-n event where the origin is missing.
    lam,x,y=.38,.61,1.23
    lim=1-exp(-lam)*(exp(-x)+exp(-y)-exp(-(x+y)))
    tests=0
    for n in (20,64,160,400,1000,4000,16000,64000):
        pI,pX,pY=lam/n,x/n,y/n
        def no(p):
            return exp(n*log1p(-p))
        with_I=1-no(pI)
        withXYO_and_noI=(no(pI)-no(pI+pX)-no(pI+pY)+no(pI+pX+pY)
                         -(pX+pY)**n+pX**n+pY**n)
        finite=with_I+withXYO_and_noI
        assert abs(finite-lim)<3/n
        tests+=1
    # Vanishing negative atom saves global existence but leaves an escaping mode.
    a,beta=1.4,.75
    for n in (64,256,1024,4096,16384,65536,262144,1048576):
        delta=n**-beta
        p=(a/n,delta/n)
        finite=1-p[0]**n-p[1]**n
        P0=exp(n*log1p(-sum(p)))
        theta0=.5*log(delta/a)
        assert abs(P0-exp(-a))<1.5*delta and finite>1-1e-10
        assert abs(p[0]*exp(theta0)-p[1]*exp(-theta0))<1e-14
        assert abs((theta0+.5*beta*log(n))+.5*log(a))<2e-14
        tests+=1
    print("exact finite-n occurrence / escaping MLE checks:",tests)
    print("triangle limiting regular MLE probability:",round(lim,12),
          "vanishing-atom escaping fraction:",round(exp(-a),12))


if __name__=="__main__":
    likelihood_check()
    cf_check()
    mle_check()
    occupancy()
    print("OK: author replay only, not a formal or independent verification.")
