#!/usr/bin/env python3
"""#475: rational hierarchy certificates and high-precision modal Gram replay."""
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from heapq import merge
from itertools import combinations
from math import factorial, prod
from random import Random

getcontext().prec = 125


def lead(a, b):
    for k,(x,y) in enumerate(zip(a,b)):
        if x!=y:
            return k,y-x
    raise ValueError('identical polynomials')


def rate_tables(polys):
    n = len(polys)
    return {ij:lead(polys[ij[0]],polys[ij[1]]) for ij in combinations(range(n),2)}


def greedy(ids, tab, b, parent=0):
    if len(ids)==1:
        i, = ids
        return [(b[i],i)]
    h = min(tab[i,j][0] for i,j in combinations(ids,2))
    parts = []
    for i in ids:
        for p in parts:
            if tab[p[0],i][0]>h:
                p.append(i)
                break
        else:
            parts.append([i])
    merged = merge(*(greedy(p,tab,b,h) for p in parts),key=lambda x:x[0])
    return [(a+(h-parent)*j,i) for j,(a,i) in enumerate(merged)]


def det(A):
    A = [list(row) for row in A]
    z = D(1) if isinstance(A[0][0],D) else F(1)
    for k in range(len(A)):
        i = max(range(k,len(A)),key=lambda i:abs(A[i][k]))
        if not A[i][k]:
            return 0
        if i!=k:
            A[k],A[i]=A[i],A[k]
            z=-z
        p = A[k][k]
        z *= p
        for i in range(k+1,len(A)):
            r = A[i][k]/p
            for j in range(k+1,len(A)):
                A[i][j] -= r*A[k][j]
    return z


def eig(A):
    A = [list(row) for row in A]
    n = len(A)
    if n<=1:
        return [A[0][0]]
    for _ in range(5000):
        k,l = max(combinations(range(n),2),key=lambda q:abs(A[q[0]][q[1]]))
        a = A[k][l]
        if abs(a)<D('1e-92'):
            return sorted((A[i][i] for i in range(n)),reverse=True)
        tau = (A[l][l]-A[k][k])/(2*a)
        s = (D(-1) if tau<0 else D(1))/(abs(tau)+(1+tau*tau).sqrt())
        co = 1/(1+s*s).sqrt()
        si = s*co
        for i in range(n):
            if i not in (k,l):
                u,v=A[i][k],A[i][l]
                A[i][k]=A[k][i]=co*u-si*v
                A[i][l]=A[l][i]=si*u+co*v
        A[k][k]-=s*a
        A[l][l]+=s*a
        A[k][l]=A[l][k]=D(0)
    raise RuntimeError('Jacobi stalled')


def asdec(x):
    return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)


def time_moment(k,lam,design):
    if design is not None:
        return sum(w*t**k*(-lam*t).exp() if k else w*(-lam*t).exp() for t,w in design)
    # T=1, continuous observations. Entire series avoids subtraction near zero.
    s,t = D(0),D(1)
    for ell in range(480):
        r = t/(ell+k+1)
        s += r
        if abs(r)<D('1e-118'):
            return s
        t *= -lam/(ell+1)
    raise RuntimeError('moment series failed to converge')


def pred(polys, b, a, design):
    tab = rate_tables(polys)
    n = len(polys)
    exps=[0]
    coeffs=[D(1)]
    consts={}
    for k in range(1,n+1):
        cost, coef = float('inf'),D(0)
        for I in combinations(range(n),k):
            z = 2*(sum(b[i] for i in I)+sum(tab[i,j][0] for i,j in combinations(I,2)))
            if z>cost:
                continue
            groups=defaultdict(int)
            for i in I:
                groups[polys[i][0]]+=1
            key=tuple(sorted(groups.items()))
            if key not in consts:
                cols=[(l,j) for l,m in key for j in range(m)]
                K=[[time_moment(i+j,D(l+h),design)*(-1)**(i+j)
                    / (factorial(i)*factorial(j)) for h,j in cols] for l,i in cols]
                consts[key]=det(K)
                assert consts[key]>0
            c = consts[key]*D(prod(a[i]**2 for i in I))*prod(
                D(tab[i,j][1])**2 for i,j in combinations(I,2) if tab[i,j][0])
            if z<cost:
                cost,coef=z,D(0)
            coef+=c
        exps.append(cost)
        coeffs.append(coef)
    return exps,coeffs


def spectrum(polys,b,a,eps,design):
    ls=[sum(D(x)*eps**j for j,x in enumerate(p)) for p in polys]
    amps=[D(x)*eps**j for x,j in zip(a,b)]
    G=[[ai*aj*time_moment(0,li+lj,design) for lj,aj in zip(ls,amps)]
       for li,ai in zip(ls,amps)]
    return eig(G)


def rel(x,y):
    return abs(x/y-1)


def spectral_test(polys,b,a,design):
    nu,A=pred(polys,b,a,design)
    jets = greedy(list(range(len(b))),rate_tables(polys),b)
    assert [2*s for s,i in jets]==[j-i for i,j in zip(nu,nu[1:])]
    steps = 0
    for eps in map(D, ('0.002','0.0002','0.00002')):
        eigs = spectrum(polys,b,a,eps,design)
        assert min(eigs)>0
        for k in range(1,len(b)+1):
            Ek=sum(prod(I) for I in combinations(eigs,k))
            assert rel(Ek/eps**nu[k],A[k])<D('100')*eps
            steps+=1
        bet=[j-i for i,j in zip(nu,nu[1:])]
        l=0
        while l<len(bet):
            r=l+1
            while r<len(bet) and bet[r]==bet[l]:
                r+=1
            vals=[v/eps**bet[l] for v in eigs[l:r]]
            for k in range(1,r-l+1):
                assert rel(sum(prod(I) for I in combinations(vals,k)),A[l+k]/A[l])<D('200')*eps
                steps+=1
            l=r
    return nu,A,steps


def solve2(A,b):
    v,w=A
    t=det(A)
    return ((b[0]*w[1]-v[1]*b[1])/t,(v[0]*b[1]-b[0]*w[0])/t)


def multi_root_control():
    dt=D(2).ln()
    t=[j*dt for j in range(4)]
    design=[(j,D(1)/4) for j in t]
    n0=[F(1)]*4
    n1=[F(1,2)**i for i in range(4)]
    w0=[F(i) for i in range(4)]
    w1=[i*r for i,r in enumerate(n1)]
    ip=lambda a,b:sum(x*y for x,y in zip(a,b))/4
    N=[n0,n1]
    K=[[ip(c,d) for c in N] for d in N]
    U=[w0,w1]
    W=[[ip(c,d) for c in N] for d in U]
    S=[[ip(a,b)-sum(x*y for x,y in zip(W[i],solve2(K,W[j])))
        for j,b in enumerate(U)] for i,a in enumerate(U)]
    assert S==[[F(1,10),F(-3,80)],[F(-3,80),F(53,3680)]]
    approx=eig([[asdec(x)*dt*dt/2 for x in r] for r in S])
    pol=[(0,0),(0,1),(1,0),(1,1)]
    b=[0]*4
    _,_,m=spectral_test(pol,b,[1]*4,design)
    for eps in map(D,('0.002','0.0002','0.00002')):
        e=spectrum(pol,b,[1]*4,eps,design)
        assert all(rel(v/eps**2,z)<20*eps for v,z in zip(e[-2:],approx))
    lam1,lam2=approx
    return m,lam1,lam2


def main():
    rng=Random(475)
    nchecks=0
    for count in range(72):
        n=rng.randint(2,8)
        nodes=[]
        while len(nodes)<n:
            a=tuple(rng.randrange(2) for _ in range(7))
            if a not in nodes:
                nodes.append(a)
        b=[rng.randrange(5) for i in range(n)]
        tab=rate_tables(nodes)
        out=greedy(list(range(n)),tab,b)
        curr=0
        for j in range(1,n+1):
            cur=sorted(i for a,i in out[:j])
            c=out[j-1][0]
            curr+=c
            cost=lambda I: sum(b[i] for i in I)+sum(tab[i,j][0] for i,j in combinations(I,2))
            assert curr==cost(cur)==min(cost(I) for I in combinations(range(n),j))
            if j>1:
                assert out[j-2][0]<=c
            nchecks+=1
        assert out[-1][0]==max(b[i]+sum(tab[min(i,j),max(i,j)][0]
                                     for j in range(n) if j!=i) for i in range(n))

    p=[(0,0,0,0),(0,1,0,0),(0,1,0,1)]
    n,A,s1=spectral_test(p,[0]*3,[1]*3,None)
    assert n==[0,0,2,10] and rel(A[3]/A[2],D(1)/1440)<D('1e-100')
    chap=[(D(0),D('.25')),(D('.5'),D('.5')),(D(1),D('.25'))]
    n,A,s2=spectral_test(p,[0]*3,[1]*3,chap)
    assert rel(A[3]/A[2],D(1)/512)<D('1e-100')
    # A genuine three-vertex heat Laplacian L=eps(I-11'/3)+eps^3 ww'.
    w = (1,-1,0)
    proj = [[F(int(i==j))-F(1,3) for j in range(3)] for i in range(3)]
    pp = [[F(i*j,2) for j in w] for i in w]
    for e in (F(1,2),F(1,100)):
        L=[[e*a+e**3*b for a,b in zip(u,v)] for u,v in zip(proj,pp)]
        assert all(sum(r)==0 for r in L) and all(L[i][j]<0 for i,j in combinations(range(3),2))
        assert [sum(L[i][j]*w[j] for j in range(3)) for i in range(3)]==[(e+e**3)*v for v in w]
        assert [sum(L[i][j]*[1,1,-2][j] for j in range(3)) for i in range(3)]==[e,e,-2*e]
    amps=[(D(1)/j).sqrt() for j in (3,6,2)]
    n,A,s6=spectral_test(p,[0]*3,amps,None)
    assert rel(A[3]/A[2],D(1)/5760)<D('1e-100')
    n,A,s7=spectral_test(p,[0]*3,amps,chap)
    assert rel(A[3]/A[2],D(1)/2048)<D('1e-100')
    p2=[(0,0,0),(0,1,0),(1,0,0),(1,0,1),(2,0,0)]
    n,A,s3=spectral_test(p2,[0,1,0,0,2],[2,-1,3,1,2],None)
    assert n==[0,0,0,4,8,12]
    s4,lam1,lam2=multi_root_control()

    # Monic weighted optimum for m=1, lambda0=1, T=3. The second extremum
    # is the interior t=1+a; a=e^{-1-a}; derived here by elementary calculus.
    lo,hi=D(0),D(1)
    for _ in range(420):
        a=(lo+hi)/2
        if a>(-1-a).exp():
            hi=a
        else:
            lo=a
    a=(lo+hi)/2
    t1=1+a
    w0=1/(1+t1.exp())
    des=[(D(0),w0),(t1,1-w0)]
    n,A,s5=spectral_test([(1,0),(1,1)],[0,0],[1,1],des)
    assert rel(A[2]/A[1],a*a/2)<D('1e-100')
    print('exact hierarchy minimum/prefix comparisons:',nchecks)
    print('high-precision eigenvalue symmetric-function and block-constant checks:',s1+s2+s3+s4+s5+s6+s7)
    print('two-cluster weak constants:',format(lam1,'.12g'),format(lam2,'.12g'))
    print('nested 3-mode lambda_min: uniform 1/1440; Chebyshev-Lobatto optimum 1/512')
    print('three-vertex heat graph vertex-1 constants: 1/5760 and 1/2048; vertex 3 misses the w mode')
    print('weighted 2-mode design second time and constant:',format(t1,'.12g'),format(a*a/2,'.12g'))
    print('author replay: PASS')


if __name__=='__main__':
    main()
