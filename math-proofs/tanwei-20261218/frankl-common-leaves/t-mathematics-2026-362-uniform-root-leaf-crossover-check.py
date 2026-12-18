#!/usr/bin/env python3
"""TV #362: exact balanced-gate and whole-cube controls (standard library)."""
from fractions import Fraction as Q
from math import log2,log
from random import Random


def ceil(q):
    return -((-q.numerator)//q.denominator)


def gate(s,m,d,h):
    assert 0<=d<=m and 0<=h<=s
    a,b=1<<h,1<<d
    n=a+b
    old=Q(h*a+2*s*b,2*s*n)
    leaf=Q(1,2)-Q(d*a,2*m*n)
    if h==s:
        old=(n*old-1)/(n-1)
        leaf=(n*leaf-Q(m-d,2*m))/(n-1)
    return old,leaf


def bound(s,m):
    k=(s-1).bit_length()
    w=Q(1,1<<k)
    lam=s*w
    S=s+m
    d=Q(s*m,S)*(1-w)-Q(m*k,S)
    assert 0<d<m and k+d<s and k<=s-2
    dlo=int(d)
    dhi=ceil(d)
    a=gate(s,m,dlo,dlo+k)
    b=gate(s,m,dhi,dhi+k)
    t=d-dlo
    official=(Q(m,2*S)+(k+2*s*w)/(2*S*(1+w)))
    p,q=[(1-t)*x+t*y for x,y in zip(a,b)]
    assert p<=official
    if dhi+k<s:
        assert p==q==official
    else:
        assert m>2*s
        assert 0<=2*S*(q-official)<=Q(3,2*((1<<s)-1))
    return max(p,q)


def truth_tables(s,m,d,h):
    # Reconstruct the actual test, including the single removed top row in the
    # active block if h=s and all neutral-leaf copies of that row.
    C=(1<<s)-1
    A=(1<<d)-1
    F={x|(z<<s) for x in range(1<<s) for z in range(1<<m)
       if x==C or (x<(1<<h) and z&A==0)}
    assert all(x|y in F for x in F for y in F)
    assert all(x|C|(1<<(s+j)) in F for x in F for j in range(m))
    N=len(F)
    p=Q(sum((x&C).bit_count() for x in F),s*N)
    q=Q(sum((x>>s).bit_count() for x in F),m*N)
    assert (p,q)==gate(s,m,d,h)
    return F


def closure(F,G):
    while True:
        C=F|{x|y for x in F for y in F}|{x|g for x in F for g in G}
        if C==F: return F
        F=C


def interval(x,y):
    d=x^y
    t=d
    while True:
        yield x|t
        if not t: return
        t=(t-1)&d


def compress_check(s,m,F):
    C=(1<<s)-1
    U={x>>s for x in F}
    N_T=sum(x&C==C for x in F)
    assert 0<=len(U)-N_T<=1 and N_T>0
    t=Q(N_T,len(F))
    q=Q(len(U),N_T)
    assert 1<=q<=Q(1<<m,(1<<m)-1)
    curr={x:x for x in F}
    for j in (*range(s,s+m),*range(s)):
        bit=1<<j
        group=set(curr.values())
        curr={x:(y if (y|bit) in group else y|bit) for x,y in curr.items()}
    assert all(z==zp for z,zp in curr.items() if z&C==C)
    seen=set()
    M=0
    intervalmass=0
    for z,zp in curr.items():
        I=set(interval(z,zp))
        assert seen.isdisjoint(I)
        assert all(x>>s in U for x in I)
        M+=(z^zp).bit_count()
        intervalmass+=len(I)
        seen|=I
    assert len(seen)==intervalmass<=len(U)*(1<<s)
    D=(s+m)*len(F)-2*sum(z.bit_count() for z in F)
    if t<1:
        assert D<=M<=float((1-t)*len(F))*log2(float((q*(1<<s)-1)*t/(1-t)))+1e-9
    else:
        assert D<=M==0
    return len(U)>N_T


if __name__=='__main__':
    n0=n1=0
    rng=Random(362)
    for s,m in ((3,1),(3,2),(3,4),(4,2),(4,3)):
        C=(1<<s)-1
        G=(0,*[C|(1<<(s+j)) for j in range(m)])
        fs=[{0},{1},{1<<s},set(range(1<<s))]
        fs += [set(rng.sample(range(1<<(s+m)),k)) for k in range(1,7) for _ in range(5)]
        fs=[closure(a,G) for a in fs]
        fs.extend(truth_tables(s,m,d,h) for d in range(m+1) for h in range(s+1))
        for f in fs:
            n0+=1
            n1+=compress_check(s,m,f)
    assert n1>0
    print('Whole-cube raw tests:',n0,'missing T at empty tail:',n1)
    cases=0
    for s in range(4,129):
        for m in (1,2,3,s//2,s,s+1,s*s,s**4):
            p=bound(s,m)
            assert 2*(s+m)*p<=m+log2(s)+2+float(Q(3,2*((1<<s)-1)))+1e-10
            cases+=1
    print('Exact gate-mixture control cases:',cases)
    print('Asymptotic lower additive constant:',log2(log(2))+1/log(2))
