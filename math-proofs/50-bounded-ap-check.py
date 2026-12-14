"""Small independent diagnostics for note 50 (no third-party packages).
No sampling in the modular selector or AP tests. Grid stress cases use a fixed
seed, exact integers and rational floors. This is not an asymptotic proof.
"""
from itertools import product
from math import isqrt
from random import Random

def cp(x): return isqrt(x-1)+1
def icube(x):
    a,b=0,1
    while b**3<=x:b*=2
    while b-a>1:
        c=(a+b)//2
        if c**3<=x:a=c
        else:b=c
    return a

def scale(x):
    assert x>=1
    s=1
    while s<x:s*=4
    assert s<=4*x and s//4<x
    return s

def norm(a,w,sign):
    m=len(a); r=(m+1)*w
    for j in range(m+1):
        v=tuple((sign*x+j*w)%r for x in a)
        if max(v)<r-w:return j,v
    raise AssertionError('no unwrapped cut')

def incidence(a,delta,w):
    m=len(a); r=(m+1)*w
    b=tuple((v+d)%r for v,d in zip(a,delta))
    i,x=norm(a,w,1); j,y=norm(b,w,-1)
    # Minimal passing thresholds; all larger vectors preserve the comparison.
    U=tuple(v+max(d,1) for v,d in zip(x,delta))
    V=tuple(v+max(d,1) for v,d in zip(y,delta))
    z=tuple((v+i*w)%r for v in b)
    z2=tuple((-v+j*w)%r for v in a)
    assert z==tuple(v+d for v,d in zip(x,delta))
    assert z2==tuple(v+d for v,d in zip(y,delta))
    assert sum(x)<=sum(z)-3*m and all(v>=b0 for v,b0 in zip(U,z))
    assert sum(y)<=sum(z2)-3*m and all(v>=a0 for v,a0 in zip(V,z2))
    return i!=j

def check_modular():
    cases=diff=0
    for m in (1,2,3):
        w=4; r=(m+1)*w
        gaps=[v for v in product(range(w+1),repeat=m) if sum(v)>=3*m]
        for a in product(range(r),repeat=m):
            for ds in gaps:
                diff+=incidence(a,ds,w)
                cases+=1
    assert 0<diff<cases
    print('modular tests:',cases,'different left/right cuts:',diff)

def check_aps():
    cases=small=0
    for H in range(3,12):
        for a in range(H+1):
            for b in range(a+1,H+1):
                for c in range(a+1,b):
                    e=a+b-c
                    if c>=e:continue
                    for m in (1,3,7,12):
                        w=16*H*H*m; R=(m+1)*w
                        for seed in (3,5,7):
                            slopes=[(i**2+3*seed*i+a+1)%seed for i in range(m-1)]+[seed]
                            def word(pos):
                                return [(10**12+i+(2*pos-a-b)*t,10**12+i-(2*pos-a-b)*t)
                                        for i,t in enumerate(slopes)]
                            def E(pos):return [x*x+y*y for x,y in word(pos)]
                            A=E(c);B=E(a)
                            assert E(e)==A and E(b)==B
                            def distances(l,r):
                                return [sum((x-y)**2 for x,y in zip(u,v)) for u,v in zip(word(l),word(r))]
                            inn=distances(c,e); out=distances(a,b)
                            S=scale(sum(out))
                            for i,t in enumerate(slopes):
                                gap=B[i]-A[i]
                                assert gap==(c-a)*(b-c)*8*t*t
                                assert out[i]<=H*H*gap and gap<=out[i]
                                assert gap<=H*H*inn[i]
                                small+=gap>inn[i]
                            alpha=[z*w//S for z in A];beta=[z*w//S for z in B]
                            delta=tuple(y-x for x,y in zip(alpha,beta))
                            assert min(delta)>=0 and max(delta)<=w and sum(delta)>=3*m
                            incidence(tuple(a0%R for a0 in alpha),delta,w)
                            cases+=1
    assert small>0 # the inner distance must not be substituted for the gap
    print('symmetric progressions:',cases,'blocks needing inner-pair correction:',small)

def grids(X,m,n,L,S,H):
    s=len(X)//n; w=16*H*H*m
    assert isqrt(S)**2==S and 1<=s<=m and 1<=L<=w
    M=cp((H*H*w*n+L-1)//L)
    assert (M-1)**2*L<H*H*w*n<=M*M*L
    P=max(1,icube(L*s//m))
    assert 8*m*P**3>=L*s
    unit=isqrt(S); den=unit*P
    for j in range(P):
        values=[v*M*P+j*unit for v in X]
        bad=[min(t%den,(-t)%den)<=unit for t in values]
        if sum(bad)*P<=3*len(X):
            raw=[t//den for t in values]
            return M,P,j,raw,bad
    raise AssertionError('no good shift')

def check_grid():
    rng=Random(160);cases=equal=distinct=nonzero=0
    for case in range(600):
        H=rng.choice((3,5,9))
        n=rng.choice((1,2,4))
        m=rng.choice((4,8,16,32,64))
        w=16*H*H*m; s=rng.randint(1,m)
        L=1<<rng.randrange(w.bit_length())
        S=4**rng.randint(5,32)
        X=[10**42+rng.getrandbits(80) for _ in range(n*s)]
        Y=X[:]
        if case%3==0:Y[0]+=1
        elif case%3==1:Y[-1]+=isqrt(S)
        else:
            cap=isqrt(S//len(X))
            Y=[x+rng.randint(-cap,cap) for x in X]
        M,P,j,a,bad=grids(X,m,n,L,S,H)
        nonzero+=j!=0
        den=isqrt(S)*P
        b=[(y*M*P+j*isqrt(S))//den for y in Y]
        dist=sum((x-y)**2 for x,y in zip(X,Y))
        assert dist<=S and max(abs(x-y) for x,y in zip(a,b))<=M
        diffs=[i for i,(x,y) in enumerate(zip(a,b)) if (x-y)%(M+2)]
        assert len(diffs)*P<=(3+64*H**4)*n*s
        for i in diffs:
            if not bad[i]:assert abs(X[i]-Y[i])*M*P>=isqrt(S)
        if not diffs:
            assert a==b
            for k in range(s):
                sq=sum((X[i]-Y[i])**2 for i in range(k*n,k*n+n))
                assert sq*w*H*H<S*L
            equal+=1
        else:distinct+=1
        cases+=1
    assert min(equal,distinct,nonzero)>0
    print('integer grids:',cases,'coincident:',equal,'distinct:',distinct,'nonzero cuts:',nonzero)

if __name__=='__main__':
    check_modular()
    check_aps()
    check_grid()
