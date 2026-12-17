# 98B — direct check of (4), (5). 探微. Python 3, stdlib.
from collections import defaultdict
from fractions import Fraction as Q
from math import fsum,log
def verify(P,n,d,gap):
    def marginal(ids):
        M=defaultdict(Q)
        for v,p in P.items(): M[tuple(v[i] for i in ids)]+=p
        return M
    assert len(marginal([0,1]))==n*d
    assert set(marginal([0,1]).values())=={Q(1,n*d)}
    for c in marginal([2]):
        assert min(len({v[i] for v in P if v[2]==c[0]}) for i in (0,1))==1
    def h(*ids):
        return -fsum(float(p)*log(float(p)) for p in marginal(ids).values())
    x,y=(h(0,c)+h(1,c)-h(0,1,c)-h(c) for c in (2,3))
    z=h(2)+h(3)-h(2,3)
    assert abs(x)<1e-10 and y>0 and z>=-1e-10
    assert abs(y+z-log(n/d)-gap)<1e-10 and gap<0
    return y,z,gap
def ring(n):
    k=2*n//3
    hs=[2]*(2*n-3*k)+[1]*(4*k-2*n)
    assert len(hs)==k
    j=0
    P=defaultdict(Q)
    for i,h in enumerate(hs):
        for a in range(-h,2+hs[(i+1)%k]):
            s=(j+h+a)%(2*n)
            c=(s-(a<=0))%(2*n)
            P[s//2,((s+1)//2)%n,c,i]+=Q(1,(2 if a in (0,1) else 4)*n)
        j+=h+2
    return verify(P,n,2,3*k/(2*n)*log(8/9))
def affine(p,U):
    n=p*p; d=p
    L=defaultdict(list);R=defaultdict(list);P=defaultdict(Q)
    for x in range(p):
        for y in range(p):
            for m in range(p):
                a=p*x+y; b=p*m+(y-m*x)%p
                L[a].append(b);R[b].append(a)
    for b in R:
        for a in R[b]:
            if b not in U: P[a,b,a,b]+=Q(1,n*d);continue
            for j in R[b]:
                for t in L[j]:
                    if t!=b:
                        P[a,b,n+b if a==j else a,t]+=Q(1,2*n*d*(d-1)*(1 if a==j else d-1))
    gap=len(U)/n*(log(d/(2*(d-1)))-(d-.5)*log(1+1/(4*d*(d-1))))
    return verify(P,n,d,gap)
for n in range(3,65):
    q=ring(n)
    if n<=5: print('C',2*n,q)
for p in (2,3,5,7,11):
    for U in ([0],range(p)):
        print('affine',p,len(U),affine(p,U))
print('OK: 62 cycles, 10 regular tests')
