#!/usr/bin/env python3
"""Equality audit for certificate 95, 探微.
Usage: python check-equality.py 95-necklace-verify.py table-a.txt table-b.txt
The first argument is the trusted companion verifier in the same proof package.
"""
from itertools import product
from fractions import Fraction as F
from math import lcm
from runpy import run_path
import sys
if not __debug__:
    raise RuntimeError("Do not disable assertions.")
V=run_path(sys.argv.pop(1))
h=F(1,50)
groups=[[] for _ in range(4)]
def push(zone,row):
    X,U,M=row
    if zone==1:
        assert all(x>0 for j,x in enumerate(M) if j not in (4,5))
    else:
        assert min(M)>0
    for j in range(8):
        a,k=divmod(j,2)
        X0=tuple(X[(a+k+(1-2*k)*i)%4] for i in range(4))
        U0=tuple(U[(a+(1-2*k)*i)%4] for i in range(4))
        m=M[j]
        g=0
        if zone==1 and j in (0,1):g=1
        if zone==2 and j in (0,7):g=2
        if zone==2 and j in (1,6):g=3
        special=(zone==1 and j in (2,7) and X[2]==X[3]==0)
        l=lcm(*(z.denominator for z in X0+U0+(m,)))
        coeff=tuple(int(l*z) for z in X0+U0+(m,))
        groups[g].append((*coeff,special))
for r in V["R"].values():
    push(0,r)
for i,v,w in product(range(6),(0,h),(0,h)):
    push(1,V["envelope1"](F(9,10)+i*h,v,w))
for i,j,v in product(range(9),range(9),(0,h)):
    push(2,V["zone2"]((F(i-4,200),F(j-4,200)),v,i,j))
def check():
    count=zeros=0
    seen=[]
    for g,rows in enumerate(groups):
        for row in rows:
            if g==0: seen.append(row)
            a,b,c,d,e,f,k,l,m,s=row
            A=4*(a+b)+e
            B=4*(b+c)+f
            C=4*(c+d)+k
            D=4*(a+d)+l
            E=4*m
            for x,y,z,w,u,v,q,r,n,t in seen:
                diff=A*x+B*w+C*z+D*y + a*u+b*r+c*q+d*v - E*n
                if s and t:
                    assert diff==0
                    zeros+=1
                else:
                    assert diff>0
            count+=len(seen)
        if g: seen.extend(rows)
    assert (count,zeros)==(16623744,78)
    print("Only exceptional controls:",zeros,"pairs among",count)
check()
