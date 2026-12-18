#!/usr/bin/env python3
"""TV #363: exact gate interpolation and discrete whole-cube controls."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import log2, log


def ceil(q):
    return -((-q.numerator)//q.denominator)


def logceil(q):
    assert q>=1
    k=max(0,q.numerator.bit_length()-q.denominator.bit_length())
    while (1<<k)<q:k+=1
    while k and (1<<(k-1))>=q:k-=1
    return k


def gate(s,m,d,h):
    assert 0<=d<=m and 0<=h<=s
    A=1<<(h+m-d)
    U=1<<m
    J=(1<<(m-d))-1
    N=A+U-1
    p=Q(h*A+2*s*(U-1),2*s*N)
    q=Q((m-d)*A+m*U,2*m*N)
    p0,q0=p,q
    if h==s:
        # J duplicated full-root rows, present in both constituent families.
        # Active leaves are absent there. Neutral occurrence mass = m-d times
        # half of the full neutral cube (the excluded all-empty row adds zero).
        p=Q(h*A+2*s*(U-1)-2*s*J,2*s*(N-J))
        q=Q((m-d)*A+m*U-(m-d)*(J+1),2*m*(N-J))
    return (p,q),(p0,q0)


def interpolate(s,m):
    U=1<<m
    S=s+m
    a=Q(U-1,U)
    E=s*a
    k=logceil(E)
    w=Q(1,1<<k)
    lam=E*w
    assert Q(1,2)<lam<=1
    beta=2*a-1
    d=Q(m,S)*(s*(1-beta*w)-k)
    assert 0<d<m and d+k<s and d+k>=0
    dlo,dhi=int(d),ceil(d)
    p0,r0=gate(s,m,dlo,dlo+k)
    p1,r1=gate(s,m,dhi,dhi+k)
    v=d-dlo
    val=[(1-v)*x+v*y for x,y in zip(p0,p1)]
    ref=[(1-v)*x+v*y for x,y in zip(r0,r1)]
    ideal=(m+(k+(2*E+m*(1-a))*w)/(1+a*w))/(2*S)
    assert ref==[ideal,ideal]
    if dhi+k<s:
        assert val==ref
    else:
        assert m>s and val[0]<=ideal and 2*S*(val[1]-ideal)<=Q(5,1<<s)
    assert 2*S*max(val)<=m+k+2*lam+Q(1,s)+Q(5,1<<s)
    return max(val)


def closed(a):
    return all(x|y in a for x in a for y in a)


def test_gates(s,m,d,h):
    T=(1<<s)-1
    act=(1<<d)-1
    F={x|(z<<s) for x,z in product(range(1<<s),range(1<<m))
       if (x==T and z!=0) or (x<(1<<h) and not (z&act))}
    assert closed(F) and all(x|T|(1<<(s+j)) in F for x in F for j in range(m))
    p=Q(sum((x&T).bit_count() for x in F),s*len(F))
    q=Q(sum((x>>s).bit_count() for x in F),m*len(F))
    assert (p,q)==gate(s,m,d,h)[0]
    return F


def closure(a,gs):
    while True:
        b=a|{x|y for x,y in product(a,a)}|{x|g for x,g in product(a,gs)}
        if a==b:return a
        a=b


def linterp(L):
    assert L>=1
    k=max(0,L.numerator.bit_length()-L.denominator.bit_length())
    while (1<<k)>L:k-=1
    return k+L/(1<<k)-1


def compress_control(s,m,F):
    T=(1<<s)-1
    n=len(F)
    U={z>>s for z in F}
    top=[z for z in F if z&T==T]
    cnt=len(top)
    assert 0<=len(U)-cnt<=1
    curr={x:x for x in F}
    for j in (*range(s,s+m),*range(s)):
        v=1<<j
        S=set(curr.values())
        curr={x:(y if y|v in S else y|v) for x,y in curr.items()}
    assert all(curr[x]==x for x in top)
    lengths=[(x^y).bit_count() for x,y in curr.items() if x&T!=T]
    M=sum(lengths)
    vol=sum(1<<d for d in lengths)
    assert vol<=len(U)*(1<<s)-cnt
    if lengths:
        assert M<=len(lengths)*linterp(Q((1<<s)*len(U)-cnt,len(lengths)))
    ups=set(curr.values())
    B=sum((x^(1<<i)) not in ups for x in ups for i in range(s+m))
    assert (s+m)*n-2*sum(x.bit_count() for x in F)==2*M-B
    assert B>=n*(s+m-log2(n))-1e-9
    t=Q(cnt,n)
    u=Q(len(U),n)
    a=Q((1<<m)-1,1<<m)
    assert t>=a*u
    assert 0<u<=1


if __name__=='__main__':
    r=Random(363);tests=0
    for s,m in ((3,1),(3,2),(4,2),(4,3),(5,1)):
        T=(1<<s)-1
        gs=[T|(1<<(s+j)) for j in range(m)]
        fs=[test_gates(s,m,d,h) for d,h in product(range(m+1),range(s+1))]
        fs += [closure(set(r.sample(range(1<<(s+m)),k)),gs)
               for k in range(1,6) for _ in range(8)]
        for F in fs:
            compress_control(s,m,F)
            tests+=1
    print('full compression / exact gate controls:',tests)
    samples=0
    for s in range(8,257):
        for m in (1,2,3,7,s//2,s,2*s,s*s,1000):
            interpolate(s,m)
            samples+=1
    print('exact interpolated parameter controls:',samples)
    lam=1/(2*log(2))
    print('phase minimum',2*lam-log2(lam),'phase maximum',2)
