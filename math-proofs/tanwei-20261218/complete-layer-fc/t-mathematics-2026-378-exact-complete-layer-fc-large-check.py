#!/usr/bin/env python3
"""Exact finite replay for the high-hole downward-chain FC certificate."""
from itertools import combinations
from fractions import Fraction as F
from math import comb

def closed(B):
    return all(x|y in B for x,y in combinations(B,2))

def rise(B,d):
    out={x:x for x in B}
    for j in range(d):
        bit=1<<j; cur=set(out.values())
        out={x:(z|bit if (z|bit not in cur) else z) for x,z in out.items()}
    return out

def submasks(x):
    y=x
    while True:
        yield y
        if not y:return
        y=(y-1)&x

def cutoff(d):
    n=d-1
    b=1; Fsum=0
    for r in range(n+1):
        if (n-r)*b<Fsum+b:
            return r, Fsum, b
        Fsum+=b
        b=b*(n-r)//(r+1)
    raise AssertionError

def cert(d):
    r,Fsum,b=cutoff(d)
    A=F(Fsum,b)
    gap=A-(d-r)
    K=F(Fsum-comb(d-1,r-1),comb(d-1,r-1))
    if gap<=K/3:return True
    c=[F(sum(comb(d-1,i) for i in range(j+1)), (d-1-j)*comb(d-1,j))
       for j in range(r)]
    assert all(0<c[j]<=1 and (j==0 or c[j-1]<=c[j]) for j in range(r))
    gamma=[F(1,3)]+[(1+c[j-1])/3 for j in range(1,r)]
    # Independent exact feasibility of the weights used in the proof.
    for j in range(r):
        assert gamma[j]<=1+c[j]
        for s in range(2,j+2):
            assert s*gamma[j]<=sum(comb(s,t)*(1+c[j+1-s+t]-gamma[j+1-s+t])
                                    for t in range(s-1))
    for l in range(1,r+1):
        assert sum(gamma[j]*comb(d,j) for j in range(l))<=l*comb(d,l)*c[l-1]
    score=sum(gamma[j]*F(j*comb(d,j),r*comb(d,r)) for j in range(r))
    return gap<=score

def check(B,d,im,r):
    M=1<<d;C=set(range(M))
    U={x for x in C if x.bit_count()>r}
    if not all((x|y) in B for x in B for y in U):return 0
    Q={y for y in C if any(x&y==x for x in B)}
    P=set(im.values()); Z0=C-Q
    T=Q-P; H={z for z in T if z.bit_count()==r}
    assert H.isdisjoint(B)
    W=[];A1=set();multi=set();reserv=set()
    for x,z in im.items():
        V=z^x; s=V.bit_count()
        W.extend(z^(1<<i) for i in range(d) if V>>i&1)
        if s==1:A1.add(x)
        if s>=2:
            multi|={z^(1<<i) for i in range(d) if V>>i&1}
            reserv|={x|y for y in submasks(V) if y.bit_count()<=s-2}
    W=set(W)
    assert A1|multi==W
    low={x for x in T if x.bit_count()<r}
    free=low-W
    assert reserv<=free and len(reserv)*2>=len(multi)
    bad=low-B
    assert bad<=free|multi
    assert all(t.bit_count()<=r for t in T)
    miss=[0]*(r+1)
    for x in T:
        for i in range(d):
            if x>>i&1 and x^(1<<i) in Z0:
                miss[x.bit_count()]+=1
    c=[F(sum(comb(d-1,i) for i in range(j+1)),(d-1-j)*comb(d-1,j))
       for j in range(r)]
    gamma=[F(1,3)]+[(1+c[j-1])/3 for j in range(1,r)]
    for z in H:
        root=next(i for i in range(d) if z>>i&1
                  and not any((x&z)==x and x>>i&1 for x in B))
        assert all(y in Z0 or y in bad or y in H for y in submasks(z) if y>>root&1)
    for j in range(r):
        lhs=F(len(H)*j*comb(d,j),r*comb(d,r))
        rhs=sum(x.bit_count()==j for x in bad) + sum(
            F(miss[l]*comb(d,j),l*comb(d,l)) for l in range(j+1,r+1)
        )
        assert lhs<=rhs
    K=F(sum(comb(d-1,j) for j in range(r-1)),comb(d-1,r-1))
    J=len(free)
    assert len(H)*K<=3*J+2*sum(c[l-1]*miss[l] for l in range(1,r+1))
    g=sum(gamma[j]*F(j*comb(d,j),r*comb(d,r)) for j in range(r))
    assert len(H)*g<=sum(1+c[x.bit_count()] for x in free)+sum(c[l-1]*miss[l] for l in range(1,r+1))
    A=F(sum(comb(d-1,j) for j in range(r)),comb(d-1,r))
    S2=sum(2*x.bit_count()-d for x in B)
    assert S2>=(d-r-A+g)*len(H)
    return 1

tests=0
for d in range(2,5):
    r,_,_=cutoff(d)
    C=set(range(1<<d)); cnt=0
    for mask in range(1,1<<len(C)):
        B={x for x in C if mask>>x&1}
        if closed(B):
            cnt+=check(B,d,rise(B,d),r)
    tests+=cnt
    print('ambiguous-layer stable tests',d,r+1,cnt)
bad=[d for d in range(2,1000) if not cert(d)]
assert bad==[5,8,13,16,21,26,31,36,38,43,48,50,55,57,62,69,71,78,85,94]
assert F(8,3)**8>2000
print('total ambiguous stable tests',tests)
print('not covered by this certificate',bad)
for d in (95,100,142,1000,10000):
    print('exact threshold',d,cutoff(d)[0]+1)
print('PASS')
