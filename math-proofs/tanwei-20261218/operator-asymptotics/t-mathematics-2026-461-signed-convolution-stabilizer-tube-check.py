#!/usr/bin/env python3
"""Author replay for #461. Python 3 standard library only."""
from fractions import Fraction as Q
from math import (cos, exp, fsum, gamma, isclose, lgamma, log, log1p,
                  pi, sin, sqrt)


def momentlog(n, a):
    return (lgamma(n/2) + lgamma((a+1)/2)
            - log(pi)/2 - lgamma((n+a)/2))


def psi_minus_psi_one(n):
    # Digamma((n+1)/2) - digamma(1), by the integer/half-integer recurrence.
    if n % 2:
        return fsum(1/j for j in range(1, (n+1)//2))
    return -2*log(2) + fsum(2/(2*j+1) for j in range(n//2))


def exact_scaled_log(n, p):
    q = 1+1/(p-1)
    return (momentlog(n, p) + (p-1)*momentlog(n, q)
            - p*momentlog(n, 1) + ((n-1)/2)*log(p))


def geometric_constant(n):
    # Volume coefficient: two unit-sphere poles, each normal of dimension n-1.
    cgeo = 2**((n-1)/2)*gamma(n/2)/sqrt(pi)
    eta = -psi_minus_psi_one(n)/2-momentlog(n,1)
    return cgeo*exp(eta)


def rotation(axis, cos_, sin_):
    a,b=[j for j in range(3) if j!=axis]
    R=[[Q(int(i==j)) for j in range(3)] for i in range(3)]
    R[a][a]=R[b][b]=cos_
    R[a][b]=-sin_; R[b][a]=sin_
    return R


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rational_check():
    c,s=Q(3,5),Q(4,5)
    longitudes=[(Q(1),Q(0)), (c,s), (s,c), (Q(0),Q(1))]
    latitudes=[(Q(1),Q(0)), (c,s), (s,c), (Q(5,13),Q(12,13))]
    rotations=([rotation(j,c,sgn*s) for j in range(3) for sgn in (-1,1)]
               +[rotation(0,-1,0),rotation(2,-1,0)])
    nodes=set()
    for a,t in latitudes:
        for b,d in longitudes:
            for e1 in (-1,1):
                for e2 in (-1,1):
                    for e3 in (-1,1):
                        nodes.add((e1*a*b,e2*a*d,e3*t))
    assert all(dot(v,v)==1 for v in nodes)
    def sign(x):
        return int(x>0)-int(x<0)
    m=sum(abs(v[2]) for v in nodes)
    tests=0
    for R in rotations:
        a=[R[j][0] for j in range(3)]
        b=[R[j][2] for j in range(3)]
        assert sum(sign(v[2])*dot(b,v) for v in nodes)==m*b[2]
        for eps in [Q(-9,10),Q(-1,3),Q(0),Q(1,5),Q(4,5)]:
            assert sum(sign(v[2])*dot(b,v)*(1+eps*dot(a,v)) for v in nodes)==m*b[2]
            tests+=1
    return len(nodes),tests


def simpson(f,a,b,n):
    assert n>=2 and n%2==0
    step=(b-a)/n
    return step/3*(f(a)+f(b)+fsum((4 if i%2 else 2)*f(a+i*step)
                                  for i in range(1,n)))


def entropy_gap(eps):
    # t=cos(theta) puts the endpoint square root into sin(theta).
    size=96
    coss=[cos(2*pi*j/size) for j in range(size)]
    def row(theta):
        t=sin(theta)
        ans=fsum((1+eps*t*b)*log1p(eps*t*b) for b in coss)/size
        return 2*t*cos(theta)*ans
    return simpson(row,0,pi/2,512)


def main():
    p_values=(64,256,1024,4096,16384,65536,262144)
    ns=range(2,10)
    moment_tests=0
    for n in ns:
        goal=log(geometric_constant(n))
        errors=[]
        for p in p_values:
            err=abs(exact_scaled_log(n,p)-goal)
            assert err<(n*n+4)/p, (n,p,err)
            errors.append(err)
            moment_tests+=1
        assert all(b<a for a,b in zip(errors,errors[1:])), (n,errors)
    assert isclose(geometric_constant(2),sqrt(2*pi)/exp(1),rel_tol=1e-13)
    assert isclose(geometric_constant(3),2*exp(-.5),rel_tol=1e-13)
    assert isclose(geometric_constant(4),3*sqrt(2*pi)*exp(-4/3),rel_tol=1e-13)
    print("exact Lp sphere moment comparisons:",moment_tests)
    print("scaled constants n=2,3,4:",*[round(geometric_constant(n),12) for n in (2,3,4)])

    nodes,tests=rational_check()
    print("rational SO(3) frozen correlation:",nodes,"directions,",tests,"rotation/tilt pairs")
    entropy_tests=0
    for eps in (.05,.2,.4,.65,.9):
        gap=entropy_gap(eps)
        assert eps**2/(8*(1+eps)) < gap < eps**2/(8*(1-eps))
        c_num=simpson(lambda a:2*sin(a)*cos(a)*(1-eps*sin(a)),0,pi/2,1024)
        assert isclose(c_num,1-2*eps/3,rel_tol=2e-12)
        entropy_tests+=2
        print("SO(3) epsilon, row entropy excess, common part:",eps,round(gap,12),round(c_num,12))
    print("entropy/common overlap checks:",entropy_tests)

    rayleigh_tests=0
    for a in (.25,.5,1,1.5,2,3,4):
        lim=1-exp(-a*a/2)
        for p in p_values:
            a_p=a/sqrt(p)
            logc=log1p(-2*sin(a_p/2)**2)
            cdf=1-exp((p+1)*logc)
            assert abs(cdf-lim)<2/p, (a,p,cdf,lim)
            rayleigh_tests+=1
    print("SO(3) normal radial distribution checks:",rayleigh_tests)

    target=gamma(.25)*(8/3)**.25/(2*pi)
    errors=[]
    for p in p_values:
        p14=p**.25
        def nn(z):
            drop=2*sin(z/(2*p14))**2
            d=drop*drop*(3-drop)/2
            return exp(p*log1p(-d)) if d<1 else 0
        exact_trial=2/pi*simpson(nn,0,min(9,pi*p14/2),4096)
        err=abs(exact_trial-target)
        assert err<.4/sqrt(p), (p,exact_trial,target)
        errors.append(err)
    assert all(b<a for a,b in zip(errors,errors[1:]))
    print("quartic cos^3 frozen lower-profile comparisons:",len(p_values),
          "trial-only constant",round(target,12))
    print("OK; author replay, not a formal proof or independent replication.")


if __name__=="__main__":
    main()
