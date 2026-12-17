#!/usr/bin/env python3
"""Csirmaz–Csirmaz necklace certificate, 探微. Python 3.9+, standard library only.
Usage: python verify.py 95-necklace-table-a.txt 95-necklace-table-b.txt
The file is a list of 537 rows of 16 integers; line breaks LF.
Integer arithmetic (including exact Fractions); no optimizers, no tolerance.
"""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from math import lcm
from hashlib import sha256
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Do not disable assertions.")
data="\n".join(Path(arg).read_text(encoding="ascii").strip() for arg in sys.argv[1:])
assert sha256(data.encode()).hexdigest()=="591bdf3319645490512835bf641988c88477dfce46ec37d4edb2c9f6d75da6f6"
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mat(a,b,c):
    return ((F(a),F(b)),(F(b),F(c)))
def tr(A):
    return tuple(zip(*A))
def apply(A,p):
    return tuple(dot(row,p) for row in A)
def quad(A,p):
    return dot(p,apply(A,p))
def outer(p,q):
    return tuple(tuple(a*b for b in q) for a in p)
def flip(A):
    return tuple(row[::-1] for row in A[::-1])
def lc(*terms):
    return tuple(tuple(sum(k*M[i][j] for k,M in terms) for j in range(2)) for i in range(2))
def pos(A):
    # Symmetric Schur elimination; no roundoff
    assert tr(A)==A
    while A:
        assert A[0][0]>0
        A=tuple(tuple(u-r[0]*v/A[0][0] for u,v in zip(r[1:],A[0][1:])) for r in A[1:])
def block(A,E,C):
    return tuple(a+b for a,b in zip(A,E))+tuple(a+b for a,b in zip(tr(E),C))
def zz(A,p,i,j):
    return quad(A,p)-(A[0][0]*(i%2)+A[1][1]*(j%2))*F(1,200)**2
def orient(row,j):
    X,U,M=row
    a,k=divmod(j,2)
    return (tuple(X[(a+k+(-1)**k*i)%4] for i in range(4)),
            tuple(U[(a+(-1)**k*i)%4] for i in range(4)),M[j])
def uncoupled(X,Y):
    x,u,m=X
    y,v,n=Y
    return sum((x[i]+x[(i+1)%4])*y[-i]+F(1,4)*(u[i]*y[-i]+x[i]*v[-i]) for i in range(4))-m*n
H=F(1,50)
I=mat(1,0,1)
D=mat(1,0,-1)
alpha,beta,mu,nu=[F(z,192) for z in (551,25,-89,-295)]
T1=(F(25,16),F(3,16))
T2=(F(15,8),F(-3,8))
G=(F(7,8),F(-3,8))
B1=lc((1,mat(beta/2,1+(alpha+mu)/4,nu/2)),(-1,outer(T1,T1)))
B2=lc((1,mat(1+alpha/2,(beta+nu)/4,1+mu/2)),(-1,outer(T2,T2)))
S1=mat("-2.75",".44","-.05")
e=(1,0)
delta=F(".26")
S2=lc((-2,S1),(8,outer(T1,T1)),(-8,outer(T1,e)),(-8,outer(e,T1)),(delta,I))
P1=lc((-F(1,2),B1),(F(".107"),I))
tau=F("-4.825")
L=lc((4,P1),(5,S1),(-tau/8,D))
Q1=lc((F(7,6),L),(-F(1,6),flip(L)))
Q2=lc((tau,D),(-1,Q1))
P2=lc((F(7,32),Q2),(F(1,32),flip(Q2)),(tau/32,D),(-F(5,8),S2))
def zone2(p,v=0,i=0,j=0):
    h,k=p
    t,w=h+F(1,8),k+F(1,8)
    def values(h,k,i,j):
        z=(h,k)
        return (F(31,64)+alpha*h+beta*k+zz(Q1,z,i,j)+F(v,4),
                F(9,64)+mu*h+nu*k+zz(Q2,z,i,j)+F(v,4),
                F(5,4)+dot(T1,z)+zz(S1,z,i,j),
                F(5,8)+dot(T2,z)+zz(S2,z,i,j))
    a,b,m,n=values(h,k,i,j)
    d,c,l,o=values(k,h,j,i)
    return (1,t,v,w),(a,b,c,d),(m,n,t+v,t+v,w+v,w+v,o,l)
def locP(p,q):
    h=tuple((x+y)/2 for x,y in zip(p,q))
    R=outer(apply(S1,p),apply(S2,q))
    return lc((delta/4,I),(dot(T1,h),S2),(dot(G,h),S1),(F(1,2),R),(F(1,2),tr(R)))
def locT(p,q,i):
    T,S,P,B,A,C,r=[
        (T1,S1,P1,B1,flip(Q1),Q2,F(1,3)),
        (T2,S2,P2,B2,Q1,flip(Q2),F("-.18"))
    ][i]
    M=lc((F(1,4),A),(-T[0],S))
    N=lc((F(1,4),C),(-T[1],S))
    def diag(u):
        return lc((1,P),(r*u[0],M),(r*u[1],N))
    def cols(u):
        return tr((apply(M,u),apply(N,u)))
    E=lc((F(1,2),B),(-F(1,2),outer(apply(S,p),apply(S,q))),
         ((1-r)/2,cols(p)),((1-r)/2,tr(cols(q))))
    return block(diag(q),E,diag(p))
for x,y in product(range(-2,3),repeat=2):
    p=(F(x,100),F(y,100))
    X,U,M=zone2(p)
    assert (M[0]-1)*(M[1]-X[1])-X[1]==quad(locP(p,p),p)
for h,k,l,m in product((-H,F(0),H),repeat=4):
    p,q=(h,k),(l,m)
    for i in (0,1):
        assert uncoupled(orient(zone2(p),i),orient(zone2(q),i))==quad(locT(p,q,i),p+q)
for h,k,l,m in product((-H,H),repeat=4):
    p,q=(h,k),(l,m)
    pos(locP(p,q))
    for i in (0,1):
        pos(locT(p,q,i))
print("Polynomial identities: 25 + 162 exact tests. 48 positive definite corner matrices.")
def steps(T):
    return list(zip(T,T[1:]))
def boxes(T,V,W):
    for t,v,w in product(steps(T),steps(V),steps(W)):
        if t[1]<=w[0]: continue
        if t[0]>=900 and v[1]<=20 and w[1]<=20: continue
        if min(t[0],w[0])>=105 and max(t[1],w[1])<=145 and v[1]<=20: continue
        pts=set()
        for i,j,k in product(t,v,w):
            if i>=k: pts.add((i,j,k))
            if w[0]<=i<=w[1]: pts.add((i,j,i))
            if t[0]<=k<=t[1]: pts.add((k,j,k))
        assert pts
        yield sorted(pts)
Z=list(boxes([0,40,75,90,105,118,132,145,160,190,250,320,420,540,660,750,810,860,900,1000],
             [0,20],[0,20,55,80,95,105,115,125,135,145,160,190,300,500,1000]))
Z+=list(boxes([0,80,200,400,580,800,1000],[20,140,450,1000],[0,60,200,500,1000]))
R={}
for line in data.splitlines():
    raw=tuple(map(int,line.split()))
    assert len(raw)==16 and raw[0]==10**10
    key=tuple(z//10**7 for z in raw[1:4])
    assert key not in R and all(z%10**7==0 for z in raw[1:4])
    R[key]=(raw[:4],raw[4:8],raw[8:])
assert set(R)==set().union(*Z) and len(R)==537
def cap(row,i):
    x,u,m=orient(row,2*i)
    return x[0],x[1],m-x[0],row[2][2*i+1]-x[1]
def slack(r):
    x,y,a,b=r
    return a*b-x*y
for row in R.values():
    for i in range(4):
        c=cap(row,i)
        assert min(c)>=0 and slack(c)>=0
pairs={(p,q) for z in Z for p,q in combinations(z,2) if all(a<=b for a,b in zip(p,q))}
negative=0
for p,q in pairs:
    for i in range(4):
        s,t=cap(R[p],i),cap(R[q],i)
        x,y,a,b=s
        X,Y,A,B=t
        z=a*B+b*A-x*Y-y*X
        if z<0:
            negative+=1
            assert z*z<=4*slack(s)*slack(t)
print("Cells",len(Z),"ordinary vertices",len(R),"comparable pairs",len(pairs),"negative cross terms checked",negative)
def envelope1(t,v,w):
    e=F(".11")*(F(1,100)**2-(1-t)**2)
    A,B,l=F(".51"),F(".45"),F("3.12")
    return ((1,t,v,w),(1+t-3*(v+w),4*v,0,4*w),
            ((11+5*t)/8+e+A*w-B*v,(11*t+5)/8+e+A*v-B*w,t+l*v,v+t/l,v+w,v+w,w+1/l,1+l*w))
groups=[[],[],[],[]]
def addrow(row,zone):
    X,U,M=row
    assert sum(X)==sum(U) and min(X)>=0
    if zone:
        assert min(U)>=0
    for j in range(8):
        x,u,m=orient(row,j)
        assert m>=x[0]
        group=0
        if zone==1 and j in (0,1):group=1
        if zone==2 and j in (0,7):group=2
        if zone==2 and j in (1,6):group=3
        coefficients=tuple(4*(a+b)+z for a,b,z in zip(x,x[1:]+x[:1],u))+x+(-4*m,)
        vector=(x[0],x[3],x[2],x[1],u[0],u[3],u[2],u[1],m)
        den=lcm(*(a.denominator for a in coefficients+vector))
        groups[group].append((tuple(int(a*den) for a in coefficients),tuple(int(a*den) for a in vector)))
for row in R.values():
    addrow(row,0)
for i,v,w in product(range(6),(0,H),(0,H)):
    addrow(envelope1(F(9,10)+i*H,v,w),1)
for i,j,v in product(range(9),range(9),(0,H)):
    addrow(zone2((F(i-4,200),F(j-4,200)),v,i,j),2)
print("Ordered caps by group:",list(map(len,groups)))
def verify(groups):
    count=0
    seen=[]
    for g,items in enumerate(groups):
        for coeff,row in items:
            if not g:seen.append(row)
            a,b,c,d,e,f,h,k,l=coeff
            for A,B,C,D,E,G,H,K,L in seen:
                assert a*A+b*B+c*C+d*D+e*E+f*G+h*H+k*K+l*L>=0
            count+=len(seen)
        if g:seen.extend(row for _,row in items)
    n=len(seen)
    assert count==n*(n+1)//2-sum(len(g)*(len(g)+1)//2 for g in groups[1:])
    print("Global bilinear inequalities (unordered, exact):",count)
verify(groups)
