#!/usr/bin/env python3
"""TV #386. Exact shell coefficients and complement scores; no dependencies."""
from fractions import Fraction as F
from itertools import combinations
from random import Random


def bits(x):
    while x:
        y=x&-x
        yield y.bit_length()-1
        x^=y


def product(xs):
    z=F(1)
    for x in xs:
        z*=x
    return z


def shifts(n,J,T):
    a=[{(p+i)%n for p in J} for i in range(n)]
    t=[{(p+i)%n for p in T} for i in range(n)]
    assert all(t[i]<=a[i] and len(t[i])==2 for i in range(n))
    assert all(len(a[i]&a[j])<=1 for i in range(n) for j in range(i))
    return a,t


def complements(n,Js,Ts):
    C={0,(1<<n)-1}|{1<<i for i in range(n)}
    for J,T in zip(Js,Ts):
        basic=sum(1<<i for i in T)
        ex=list(J-T)
        for mask in range(1<<len(ex)):
            C.add(basic|sum(1<<ex[i] for i in bits(mask)))
    return C


def signed(n,Js,Ts,a):
    # g_i=(1+a_i) partial_i Z-Z, for the complement family generating function Z.
    A=sum(a)
    P=product(a)
    b=[product(a[i] for i in T)*product(1+a[i] for i in J-T) for J,T in zip(Js,Ts)]
    B=sum(b)
    g=[a[i]-A+P/a[i]-B for i in range(n)]
    for J,T,z in zip(Js,Ts,b):
        for i in J:
            g[i]+=z
            if i in T:
                g[i]+=z/a[i]
    assert sum(a[i]*g[i] for i in range(n))==-A*A+sum(x*x for x in a)+n*P+sum(
        z*(2-(A-sum(a[i] for i in J))) for J,z in zip(Js,b))
    return g,b


def mask(x):
    return sum(1<<i for i in x)


def explicit_control():
    n=63
    J={1,2,4,8,16,32}
    T={1,2}
    Js,Ts=shifts(n,J,T)
    C=complements(n,Js,Ts)
    U=(1<<n)-1
    assert len(C)==1073 and all(x&y in C for x in C for y in C)
    F0={U^x for x in C}
    assert all(x|y in F0 for x in F0 for y in F0)
    if_mask=mask(J)
    s=U^if_mask
    link=[x&if_mask for x in F0 if x&s==s]
    assert len(link)==23 and sum(x.bit_count() for x in link)==68
    assert sum(2*x.bit_count()-6 for x in link)==-2
    good=0
    for q in [2,4,8,16,32,64,128,256,512,1024]:
        a=tuple(F(1) if i in J else F(1,q) for i in range(n))
        G,_=signed(n,Js,Ts,a)
        h=sum(a[i]*G[i] for i in range(n))
        assert sum(G)<0
        if h>0:
            good=q
            break
    assert good
    den=sum(product(a[i] for i in bits(x)) for x in C)
    G2=[F(0) for _ in range(n)]
    for x in C:
        wt=product(a[i] for i in bits(x))
        for i in bits(x):
            G2[i]+=(1+1/a[i])*wt
    assert [y-den for y in G2]==G
    print("size, link count and rank sum, fixed normalized sign strictly fails at outside odds:",
          len(F0),len(link),sum(x.bit_count() for x in link),good,
          "opposite sign certified",h>0,flush=True)


def large_control():
    p=11
    J={i+2*p*((i*i)%p) for i in range(p)}
    T=set(sorted(J)[:2])
    n=2*(max(J)-min(J))+1
    Js,Ts=shifts(n,J,T)
    assert n<2**(p-1)+2
    rng=Random(386)
    tests=0
    for _ in range(80):
        a=tuple(rng.choice([F(1,5*n),F(1,10*n),F(1,20*n)]) if _%3==0 else
                rng.choice([F(1,6),F(1,3),F(2,3),F(1)]) for i in range(n))
        g,b=signed(n,Js,Ts,a)
        A=sum(a)
        if A<=5:
            assert sum(g)<=0
        else:
            assert sum(a[i]*g[i] for i in range(n))<=0
        tests+=1
    a=tuple(F(99,100) if i in J else F(1,2*n) for i in range(n))
    g,b=signed(n,Js,Ts,a)
    assert sum(a[i]*g[i] for i in range(n))>0
    assert sum(g[i] for i in range(n) if i not in J)<0
    print("larger linear class",n,p,tests,"dominant block branch control passed",flush=True)


def coefficient_control():
    rng=Random(386)
    count=0
    for n in range(1,6):
        for _ in range(60):
            q=[F(1+rng.randrange(12),1+rng.randrange(7)) for i in range(n)]
            F0={v for v in range(1<<n) if rng.getrandbits(1)}
            c=[F(rng.randrange(8)) for i in range(n)]
            coeff=[]
            for S in range(1<<n):
                coeff.append(sum(c[i]*sum((1 if x>>i&1 else -1)
                          for x in F0 if x&S==S) for i in range(n) if not S>>i&1))
            lhs=sum(coeff[S]*product(q[i]-1 for i in bits(S)) for S in range(1<<n))
            rhs=sum(c[i]*sum(product(q[j] for j in bits(x) if j!=i)*(1 if x>>i&1 else -1)
                             for x in F0) for i in range(n))
            assert lhs==rhs
            count+=1
    print("coefficient evaluations",count,flush=True)


if __name__=="__main__":
    coefficient_control()
    explicit_control()
    large_control()
    print("all exact checks passed")
