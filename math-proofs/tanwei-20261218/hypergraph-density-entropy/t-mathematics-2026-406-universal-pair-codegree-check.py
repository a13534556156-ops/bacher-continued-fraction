#!/usr/bin/env python3
"""#406 exact small counts and high precision limiting sanity checks, standard library."""
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import combinations,product
from math import comb

def kn(s): return tuple(combinations(range(s),2))
def kb(k): return tuple((i,j+2) for i in range(2) for j in range(k))
def dist_coeff(E):
    n=1+max(max(x) for x in E)
    C=Counter()
    for J in range(1<<len(E)):
        B=[(1<<u)|(1<<v) for i,(u,v) in enumerate(E) if J>>i&1]
        poly=[0]*(n+1)
        for A in range(1<<n):
            if all((A&b)!=b for b in B):
                poly[A.bit_count()]+=1
        C[tuple(poly)]+=(-1)**J.bit_count()
    return n,[(a,c) for a,c in C.items() if c]

def density(E,m,u):
    n,P=dist_coeff(E)
    if isinstance(u,F):
        h,q=u.numerator,u.denominator
        d=q-h
        return F(sum(c*sum(w*h**j*d**(n-j) for j,w in enumerate(z))**m
                     for z,c in P),q**(n*m))
    v=1-u
    return sum(c*sum(w*u**j*v**(n-j) for j,w in enumerate(z))**m for z,c in P)

def direct_moments(m,u,k):
    powers=[(1-u)**i for i in range(m+1)]
    P0=(1-u)**2;P1=u*(1-u);P2=u*u
    on=off=tri=0
    for i in range(m+1):
        for a in range(m-i+1):
            for b in range(m-i-a+1):
                d=m-i-a-b
                coeff=comb(m,i)*comb(m-i,a)*comb(m-i-a,b)
                w=coeff*P2**i*P1**(a+b)*P0**d
                c=1-powers[i]+powers[i]*(1-powers[a])*(1-powers[b])
                if i==0:off+=w*c**k
                else:
                    on+=w*c**k
                    tri+=w*c
    return tri,on,off

def explicit_test(s,k,m,N,B):
    u=F(1,N);t=density(kn(s),m,u);H=density(kb(k),m,u)
    # equal atoms on [N]^m, with self-loops removed for a simple graph.
    nv=N**m
    tlo=t-F(len(kn(s)),nv)
    assert tlo>0 and H**B.denominator<tlo**B.numerator
    return s,k,m,N,B

def main():
    checked=0
    for m in (2,3,5,8):
        for u,k in product((F(1,3),F(1,7),F(2,9)),(2,3,4)):
            T,X,Y=direct_moments(m,u,k)
            assert T==density(kn(3),m,u)
            assert X+Y==density(kb(k),m,u)
            checked+=1
    print('two independent exact count methods:',checked)
    print('finite benchmarks beaten:',explicit_test(3,3,64,23,F(2)),
          explicit_test(4,3,1024,200,F(4,3)))
    with localcontext() as cx:
        cx.prec=320
        for s,k in ((3,3),(4,3),(4,4),(5,4)):
            q=s-2;B=k+q*(2*k-1);gamma=D(k)/q-1
            alpha=D(2*k*k)/B
            c0=(1+D(2*k)/gamma)*(gamma/(2*k))**(D(2*k)/(2*k+gamma))
            m=10**40
            A=(gamma/(2*k))**(D(1)/(3*k-2))
            u=A*D(m)**(-D(2*k-1)/(3*k-2))
            t=density(kn(s),m,u);U=density(kb(k),m,u)
            assert t>0 and U>0 and U.ln()/t.ln()<alpha
            assert abs(U/(t**alpha)-c0)<D('0.002')
            print('s,k,alpha,ratio,prefactor,target:',s,k,F(2*k*k,B),
                  str(U.ln()/t.ln())[:12],str(U/t**alpha)[:12],str(c0)[:12])
if __name__=='__main__': main()
