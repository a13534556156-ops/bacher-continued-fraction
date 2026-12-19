#!/usr/bin/env python3
"""#408 exact five-cycle edge-type counts; standard library."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,factorial,log,sqrt

def C(n,k): return comb(n,k) if 0<=k<=n else 0

def radial(n,w):
    d=[0]*(n+1);d[0]=1
    for _ in range(5):
        q=[0]*(n+1)
        for j,x in enumerate(d):
            if not x:continue
            for a in range(w+1):
                for b in range(w+1):
                    i=j+a-b
                    v=C(n-j,a)*C(j,w-a)*C(j,b)*C(n-j,w-b)
                    if v:
                        assert 0<=i<=n
                        q[i]+=x*v
        d=q
    return d[0],d[-1]

def explicit(m):
    w=m//10
    V=[sum(1<<i for i in a) for a in combinations(range(m),m//2)]
    R=V[0]; Z=R^((1<<m)-1)
    G=[[j for j,y in enumerate(V) if (x^y).bit_count()==2*w] for x in V]
    D=[0]*len(V);D[0]=1
    for _ in range(5):
        D=[sum(D[i] for i in v) for v in G]
    return D[0],D[V.index(Z)]

def counts(m):
    assert m%10==0
    n,w=m//2,m//10
    X,Y=radial(n,w)
    assert Y==(factorial(n)//factorial(w)**5)**2
    mult=10*C(m,n)
    return mult*X,mult*Y

def law_negative():
    s=(-1,1,1,1,1)
    states=[]
    for j in range(5):
        y=[1]*5;y[j]=-1
        e=[a*b for a,b in zip(s,y)]
        for init in (-1,1):
            a=[init]
            for z in e[:-1]:a.append(a[-1]*z)
            assert a[-1]*a[0]==e[-1]
            states.append(tuple(a))
    assert len(set(states))==10
    assert all(sum(a[i] for a in states)==0 for i in range(5))
    assert [F(sum(a[i]*a[(i+1)%5] for a in states),10) for i in range(5)]==[F(3*t,5)for t in s]

def main():
    law_negative()
    assert explicit(10)==radial(5,1)
    h=( -5+2*sqrt(10))/15
    w=sqrt(h);Z=1+10*h+5*h*h
    assert abs((20*h+20*h*h)/Z-1)<1e-12
    limits=(4*log(2)-log(Z)+log(w),4*log(2)-log(5))
    print('theory limit positive/one-frustrated:',*limits)
    for m in (10,20,50,100,200):
        X,Y=counts(m)
        plus=(5*(log(5)+m*log(2))-log(X))/m
        minus=(5*(log(5)+m*log(2))-log(Y))/m
        assert X>Y
        print('m',m,'log losses / m:',plus,minus)
        if m==10: print('m=10 ordinary hom C5 counts:',X,Y)
    print('same singleton and edge entropies; different ordinary color-template exponents')
if __name__=='__main__':main()
