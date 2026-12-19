#!/usr/bin/env python3
"""Tanwei #427. Exact arithmetic, standard library, no data files."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from random import Random

def eq_vertex(lines, eqs, wrap, i, j):
    # Lines A*x+B*y=C produce all vertices of the (at most 2-D) clipped box.
    for (a,b,c),(d,e,f) in combinations(lines,2):
        det=a*e-b*d
        if not det: continue
        x=Q(c*e-b*f,det);y=Q(a*f-c*d,det)
        if not (0<=x<=1 and 0<=y<=1):continue
        if i==j and ((x<y and wrap) or (x>y and not wrap)):continue
        if all(a*x+b*y==c for a,b,c in eqs):yield x,y

def circular(a,w,alpha):
    """One arc in even alternating circle, shifted-profit label."""
    L=len(a);assert L%2==0
    W=max(w)
    V=[(((-1)**i)*a[i],((-1)**i)*(w[i]-W)) for i in range(L)]
    P=[(0,0)]
    for v in V:P.append(tuple(a+b for a,b in zip(P[-1],v)))
    target=[alpha*x for x in P[-1]]
    corners=[(1,0,0),(1,0,1),(0,1,0),(0,1,1)]
    for i,j in product2(L):
        for wrap in ([False,True] if i==j else [i>j]):
            eq=[(-V[i][k],V[j][k],target[k]-P[j][k]+P[i][k]-int(wrap)*P[-1][k])
                for k in range(2)]
            for u,v in eq_vertex(eq+corners+([(1,-1,0)] if i==j else []),eq,wrap,i,j):
                s=i+u;t=j+v
                pieces=[(s,L),(0,t)] if wrap else [(s,t)]
                cut=(set((s%L,t%L)) if 0<sum(b-a for a,b in pieces)<L else set())
                z=[];Y=[]
                for e in range(L):
                    mass=sum(max(Q(0),min(b,e+1)-max(a,e)) for a,b in pieces)
                    y=mass if e%2==0 else 1-mass
                    Y.append(y)
                    hit=any(0<(k-e)%L<=1 for k in cut)
                    if y==1 and not hit: z.append(e)
                assert all((e+1)%L not in z for e in z)
                assert len(z)>=L//2-1
                x=[alpha if j%2==0 else 1-alpha for j in range(L)]
                assert sum(a[i]*Y[i] for i in range(L))==sum(a[i]*x[i] for i in range(L))
                assert sum((w[i]-W)*Y[i] for i in range(L))==sum((w[i]-W)*x[i] for i in range(L))
                assert sum(a[i] for i in z)<=sum(a[i]*x[i] for i in range(L))
                assert sum(w[i] for i in z)>=sum(w[i]*x[i] for i in range(L))-W
                return z
    raise AssertionError("no two-moment arc")

def product2(L):
    return ((i,j) for i in range(L) for j in range(L))

def circular_checks():
    rng=Random(427)
    count=odd=0
    for L in range(2,21):
        for _ in range(50):
            a=[rng.randrange(15) for _ in range(L)]
            w=[rng.randrange(15) for _ in range(L)]
            alpha=Q(rng.randrange(1,17),17)
            if L%2:
                A=a+[0]; B=w+[0]
                result=[i for i in circular(A,B,alpha) if i<L]
                odd+=1
            else: result=circular(a,w,alpha)
            x=[alpha if e%2==0 else 1-alpha for e in range(L)]
            assert all(e+1 not in result for e in result)
            assert sum(a[i] for i in result)<=sum(a[i]*x[i] for i in range(L))
            assert sum(w[i] for i in result)>=sum(w[i]*x[i] for i in range(L))-max(w)
            count+=1
    print("signed circular cut instances:",count,"odd paths:",odd)

def transversals(S,slots):
    S=list(S)
    return any(all(p in slots[u] for u,p in zip(S,f))
               for f in permutations(range(4),len(S)))

def subsets(S):
    S=list(S)
    for k in range(len(S)+1):
        for x in combinations(S,k):yield set(x)

def sbo(A,B,L):
    X=list(A-B);Y=list(B-A)
    for p in permutations(Y):
        f=dict(zip(X,p))
        if all(transversals((A-S)|{f[i] for i in S},L) and
               transversals((B-{f[i] for i in S})|S,L) for S in subsets(X)):
            return f
    raise AssertionError("no SBO exchange")

def sbo_controls():
    G=[{0,1},{1,2},{2,3},{0,1,2,3},{0,3},{0,2,3},{0,1,3}]
    H=[{1,2,3},{0,1},{0,2},{0,1,2,3},{2,3},{1,3},{0,1,2}]
    bases=[set(s) for s in combinations(range(7),4)
           if transversals(s,G) and transversals(s,H)]
    count=pairs=0
    for A,B in combinations(bases,2):
        f=sbo(A,B,G);g=sbo(A,B,H)
        pairs+=1
        for S in subsets(A^B):
            if any(i in S and j in S for p in (f,g) for i,j in p.items()):continue
            assert transversals(S|(A&B),G) and transversals(S|(A&B),H)
            count+=1
    print("transversal common bases:",len(bases),"base pairs:",pairs,"independent selections:",count)

def gadget_controls():
    rng=Random(438)
    # One slot set per side per model. A matching in this small graph is
    # sampled directly before the private-edge repairs.
    for _ in range(180):
        d=6;m=4
        W=12;w=[rng.randrange(W+1) for _ in range(d)]
        a=[rng.randrange(9) for _ in range(d)]
        A=[set(rng.sample(range(m),rng.randrange(1,m+1))) for _ in range(d)]
        B=[set(rng.sample(range(m),rng.randrange(1,m+1))) for _ in range(d)]
        # Edges encoded (left node, right node, e, side type); slots 0..m-1.
        E=[(m+i,m+i,i,0) for i in range(d)]
        E += [(u,m+i,i,1) for i in range(d) for u in A[i]]
        E += [(m+i,v,i,2) for i in range(d) for v in B[i]]
        rng.shuffle(E); Qset=[];L=set();R=set()
        for e in E:
            u,v,i,s=e
            if u in L or v in R:continue
            Qset.append(e);L.add(u);R.add(v)
        f=lambda e:W if e[3]==0 else Q(W+w[e[2]],2)
        c=lambda e:0 if e[3]==0 else Q(a[e[2]],2)
        out=[];S=set()
        for i in range(d):
            z=[e for e in Qset if e[2]==i and e[3]!=0]
            if len(z)==2:out+=z;S.add(i)
            else:out.append((m+i,m+i,i,0))
        assert len(set(e[0] for e in out))==len(out)==len(set(e[1] for e in out))
        assert sum(f(e) for e in out)>=sum(f(e) for e in Qset)
        assert sum(c(e) for e in out)<=sum(c(e) for e in Qset)
        assert sum(f(e) for e in out)==d*W+sum(w[i] for i in S)
    print("slot gadget half-selection repairs:",180)

def expander():
    P=[list(range(20)),
       [12,13,14,6,2,9,3,18,7,8,0,17,10,16,4,19,1,11,15,5],
       [16,6,18,1,3,11,14,4,15,13,9,7,2,17,8,12,5,10,0,19]]
    n=20
    assert all(sorted(p)==list(range(n)) for p in P)
    N=[sum(1<<j for j in set(p[i] for p in P)) for i in range(n)]
    mins=[];checks=0;opt=Q(0)
    for s in range(n//2+1):
        best=n
        for S in combinations(range(n),s):
            N0=0
            for i in S:N0|=N[i]
            best=min(best,N0.bit_count())
            checks+=1
        mins.append(best)
        opt=max(opt,Q(n+s-best,2))
    assert mins==[0,2,4,5,7,8,9,10,11,12,13]
    assert opt==10 and Q(3*n,4)-opt==5
    for N0 in (100,200,500,1000,10000):
        assert N0*(N0+1)**2 < 2**(14*N0//25)
    print("explicit expansion specimen: subsets",checks,"LP",Q(3*n,4),"OPT",opt)

if __name__=="__main__":
    circular_checks()
    sbo_controls()
    gadget_controls()
    expander()
