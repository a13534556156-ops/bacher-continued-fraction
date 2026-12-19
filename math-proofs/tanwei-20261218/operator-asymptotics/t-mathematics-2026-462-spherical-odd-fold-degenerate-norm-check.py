#!/usr/bin/env python3
"""Author replay for #462; Python 3 standard library only."""
from fractions import Fraction as F
from math import (comb, cos, exp, expm1, fsum, gamma, lgamma, log, log1p, pi,
                  prod, sin, sqrt)


def legendre(n):
    # Gauss-Legendre quadrature on [0,1].
    out=[]
    for j in range(1,(n+1)//2+1):
        x=cos(pi*(j-.25)/(n+.5))
        while True:
            prev,curr=1.,x
            for i in range(2,n+1):
                prev,curr=curr,((2*i-1)*x*curr-(i-1)*prev)/i
            derivative=n*(prev-x*curr)/(1-x*x)
            y=x-curr/derivative
            if abs(y-x)<5e-16:
                x=y
                break
            x=y
        w=1/((1-x*x)*derivative**2)
        out.append(((1-x)/2,w))
        if j!=n+1-j:
            out.append(((1+x)/2,w))
    return sorted(out)


G=legendre(84)
GI=legendre(116)


def integral(f,b,grid=G):
    return b*fsum(w*f(b*t) for t,w in grid)


def c_d(d):
    return exp(lgamma((d+1)/2)-lgamma(d/2))/sqrt(pi)


def mlog(d,m):
    return lgamma((d+1)/2)+lgamma((m+1)/2)-log(pi)/2-lgamma((d+m+1)/2)


def harmonic_psi(two_z):
    if two_z%2==0:
        return fsum(1/j for j in range(1,two_z//2))
    return -2*log(2)+fsum(2/(2*j+1) for j in range((two_z-1)//2))


def eta_exact(d,m):
    deriv=(harmonic_psi(m+1)-harmonic_psi(d+m+1))/2
    return m*deriv-mlog(d,m)


def i_m(m):
    return sqrt(pi)*gamma((m+1)/2)/(2*gamma((m+2)/2))


def loss(m,theta):
    return integral(lambda t:sin(t)**m,theta)/i_m(m)


def coefficient(d,m):
    A=1/(i_m(m)*(m+1))
    U=2*c_d(d)/(m+1)*A**(-d/(m+1))*gamma(d/(m+1))*exp(eta_exact(d,m))
    V=((m-d+1)/(2*(m+3))-m*m/(2*(m-1)))*A**(-2/(m+1))*gamma((d+2)/(m+1))/gamma(d/(m+1))
    return U,V


def check_shapes():
    rational_tests=0
    cs=[(F(1),F(0)),(F(3,5),F(4,5)),(F(12,13),F(5,13)),(F(0),F(1))]
    for m in (1,3,5,7):
        for c,s in cs:
            for t,u in cs:
                a,b=c*t,s*u
                direct=((a+b)**m+(a-b)**m)/2
                expanded=sum(comb(m,2*j)*a**(m-2*j)*b**(2*j) for j in range((m+1)//2))
                assert direct==expanded>=0
                rational_tests+=1
    geometry_tests=0
    for m in (1,3,5,7):
        for d in (1,2,3,5):
            for theta in (.04,.2,.45,.7,1.1):
                c,s=cos(theta),sin(theta)
                R0=fsum(comb(m,2*j)*c**(m-2*j)*s**(2*j)
                        *prod((2*k+1)/(m-2*k-1) for k in range(j))
                        for j in range((m+1)//2))
                # First integrate by latitude and by perpendicular azimuth instead of lune angle.
                cZ=[prod(F(2*k+1,d+2*k) for k in range(j)) for j in range((m+1)//2)]
                R1=fsum(comb(m,2*j)*c**(m-2*j)*s**(2*j)*float(cZ[j])*
                        integral(lambda a: sin(a)**(m-2*j)*cos(a)**(2*j+d-1), pi/2)
                        /integral(lambda a: sin(a)**m*cos(a)**(d-1), pi/2)
                        for j in range((m+1)//2))
                assert abs((1-loss(m,theta))-R0)<2e-13
                assert abs(R1-R0)<2e-13, (d,m,theta,R0,R1)
                geometry_tests+=1
    print("exact rational folds:",rational_tests,", independent latitude/lune triples:",geometry_tests)


def sandwich(d,m,p):
    M=exp(mlog(d,m))
    invp=1/p
    qminus=1/(p-1)
    P=p**(1/(m+1))
    K=(m+1)//2
    jac=2*c_d(d)*pi/2
    integ=[]
    for v,w in GI:
        x=pi*v/2
        t,u=sin(x),cos(x)
        weigh=jac*w*u**(d-1)
        bases=tuple(comb(m,2*j)*t**(m-2*j)*u**(2*j)*
                    prod((2*k+1)/(d+2*k) for k in range(j))/M for j in range(K))
        integ.append((weigh,bases,log(t**m/M)))

    def evalu(z):
        theta=z/P
        delta=loss(m,theta)
        if delta>=1:
            return 0.,0.
        r=1-delta
        sc=sin(theta); cc=cos(theta)
        coef=tuple(cc**(m-2*j)*sc**(2*j) for j in range(K))
        upper=[]; lower=[]
        for w,bs,lr0 in integ:
            R=fsum(a*b for a,b in zip(bs,coef))/r
            lower.append(w*R*expm1(invp*lr0))
            upper.append(w*R*expm1(qminus*log(R)))
        # The probability normalization is exact by the analytic lune formula;
        # integrate only the differences from 1 to avoid rounding amplification.
        radial=2*c_d(d)*(P*sc)**(d-1)
        f=p*log1p(-delta)
        lo=exp(f+p*log1p(fsum(lower)))*radial
        hi=exp(f+(p-1)*log1p(fsum(upper)))*radial
        return lo,hi

    end=min(pi*P/2, 7)
    out=[(w,evalu(end*x)) for x,w in G]
    return tuple(end*fsum(w*q[j] for w,q in out) for j in (0,1))


def check_sandwich():
    c3,q3=coefficient(1,3)
    assert abs(c3-3*(8/3)**.25*gamma(.25)*exp(-2.5)) < 2e-13
    assert abs(q3+2*sqrt(8/3)*gamma(.75)/gamma(.25)) < 2e-13
    tests=0
    for d,m in ((1,3),(2,3),(4,3),(1,5),(3,5),(2,7)):
        A,B=coefficient(d,m)
        distances=[]
        for p in (512,8192,131072,2097152,134217728):
            lo,hi=sandwich(d,m,p)
            scale=p**(2/(m+1))
            aa,bb=(lo/A-1)*scale,(hi/A-1)*scale
            assert aa<=bb+2e-5, (d,m,p,lo,hi)
            error=max(abs(aa-B),abs(bb-B))
            distances.append(error)
            tests+=1
        assert distances[-1] < .22*distances[0], (d,m,distances)
        assert distances[-1] < .15, (d,m,distances,B,aa,bb)
        print("folded second term",d,m,"constant",round(A,10),"coefficient",round(B,10),
              "final trial / envelope",round(aa,9),round(bb,9))
    print("two-sided quadrature comparisons:",tests)


def check_flat():
    def ldelta(theta):
        ts=[log(w)-1/sin(theta*t)**2 for t,w in G]
        a=max(ts)
        return log(theta)+a+log(fsum(exp(x-a) for x in ts))
    denom=ldelta(pi/2)
    n=0
    for L in (32,64,128,256,512):
        for z in (.65,.8,1.25,1.6):
            a=L+ldelta(z/sqrt(L))-denom
            if z<1:
                assert a < -L*(z**-2-1)*.8
            else:
                assert a > L*(1-z**-2)*.45
            n+=1
    print("log-flat threshold comparisons:",n)


def check_joint():
    n=0
    for d in (1,2,4):
        for beta in (.2,1.25):
            A3=3/8
            A1=exp(mlog(d,1)-mlog(d,3))/2
            target=2*c_d(d)*integral(lambda u:u**(d-1)*exp(-A3*u**4-beta*A1*u**2),8)
            es=[]
            for p in (256,4096,65536,1048576,16777216):
                b=beta/sqrt(p)
                ratio=b*exp(mlog(d,1)-mlog(d,3))
                P=p**.25
                def val(u):
                    t=u/P
                    a=(loss(3,t)+ratio*2*sin(t/2)**2)/(1+ratio)
                    return 2*c_d(d)*(P*sin(t))**(d-1)*exp(p*log1p(-a)) if a<1 else 0.
                value=integral(val,min(pi*P/2,8))
                es.append(abs(value/target-1))
                n+=1
            assert es[-1] < .005 and es[-1]<.05*es[0], (d,beta,es)
    print("linear/cubic crossover lune comparisons:",n)


if __name__=="__main__":
    check_shapes()
    check_sandwich()
    check_flat()
    check_joint()
    print("OK: author replay, not a formal proof or independent replication.")
