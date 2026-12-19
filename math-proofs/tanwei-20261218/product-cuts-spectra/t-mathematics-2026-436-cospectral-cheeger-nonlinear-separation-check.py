#!/usr/bin/env python3
"""Tanwei #436 finite exact replay. Python 3, standard library only."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from collections import Counter

I=([(0,1),(0,3),(1,2),(2,3)],[(4,6),(4,9),(5,6),(6,9),(7,8)],
   [3,6,9,12,5,10])
II=([(0,1),(2,3)],[(4,7),(4,9),(5,6),(5,7),(5,8),(5,9),(6,7),(6,8),(7,8),(7,9),(8,9)],
    [5,3,6,12,10,9])
def matrix(x,y,z):
    A=[[0]*10 for i in range(10)]
    for i,j in x+y+[(i,j) for j,S in enumerate(z,4) for i in range(4) if (S>>i)&1]:
        A[i][j]=A[j][i]=1
    return A
def mm(A,B):
    return [[sum(x*y for x,y in zip(aa,bb)) for bb in zip(*B)] for aa in A]
def char(A):
    n=len(A)
    I=[[F(i==j) for j in range(n)] for i in range(n)]
    B=I; out=[F(1)]
    for k in range(1,n+1):
        X=mm(A,B)
        ck=-sum(X[i][i] for i in range(n))/k
        out.append(ck)
        B=[[X[i][j]+(ck if i==j else 0) for j in range(n)] for i in range(n)]
    assert all(z==0 for row in B for z in row)
    return tuple(out)

def check_linear(A,B):
    D=list(map(sum,A))
    assert D==list(map(sum,B)) and len(set(D[:4]))==1
    R=[[int(i<4 and j<4)-2*int(i==j)+(4 if i==j and i>=4 else 0)
       for j in range(10)] for i in range(10)]
    assert mm(R,R)==[[4*(i==j) for j in range(10)] for i in range(10)]
    assert mm(mm(R,A),R)==[[4*b for b in row] for row in B]
    assert all(D[i]*R[i][j]==D[j]*R[i][j] for i in range(10) for j in range(10))
    # Redundant independent characteristic polynomial verification for random walk and adjacency.
    CA=char([[F(z,D[i]) for z in AA] for i,AA in enumerate(A)])
    CB=char([[F(z,D[i]) for z in BB] for i,BB in enumerate(B)])
    assert CA==CB
    assert char([[F(z) for z in row] for row in A])==char([[F(z) for z in row] for row in B])
    return D,CA

def graphs(spec):
    x,y,z=spec
    A,B=matrix(x,y,z),matrix(x,y,[a^15 for a in z])
    return A,B

def check_one(A):
    b=[sum(z<<j for j,z in enumerate(row)) for row in A]
    D=list(map(sum,A))
    n=len(D);U=(1<<n)-1;M=sum(D)
    vol=lambda S:sum(d for i,d in enumerate(D) if S>>i&1)
    cut=lambda S:sum((a&(U^S)).bit_count() for i,a in enumerate(b) if S>>i&1)
    ex={S:(vol(S),cut(S)) for S in range(1,U)}
    h=min(F(c,min(m,M-m)) for m,c in ex.values())
    opt=tuple((S,m) for S,(m,c) in ex.items() if F(c,min(m,M-m))==h)
    B=[S for S,m in opt if 2*m==M]
    small=[S for S,m in opt if 2*m<M]
    rho=None; pos=None; eq=None
    if not small:
        ratios={}
        for S in B:
            for T in range(1,U):
                if T==S or T&S!=T:continue
                q=sum((a&(S^T)).bit_count() for i,a in enumerate(b) if T>>i&1)
                cross=sum((a&(U^S)).bit_count() for i,a in enumerate(b) if T>>i&1)
                assert q>0
                ratios[S,T]=(F(cross-h*vol(T),q),q)
        rho=max(t[0] for t in ratios.values())
        eq=[(S,T,c) for (S,T),(z,c) in ratios.items() if z==rho]
        assert len(eq)==1
        pos=F(2*rho*eq[0][2],M)
    return h,opt,rho,pos,eq

def inner_blowup(r,t,k):
    # Finite structural prototype: blow up a cycle, then add perfect matchings
    # in the complement across a fixed equal bipartition to target degree k.
    n=r*t
    assert n%2==0 and t*2<=k and 4*k<n
    E=set()
    for j in range(r):
        for a in range(t):
            for b in range(t):
                x,y=j*t+a,((j+1)%r)*t+b
                E.add(tuple(sorted((x,y))))
    half=n//2
    while 2*len(E)<n*k:
        mat={}
        def extend(u,vis):
            for v in range(half,n):
                if v in vis or (u,v) in E:continue
                vis.add(v)
                if v not in mat or extend(mat[v],vis):
                    mat[v]=u
                    return True
            return False
        assert all(extend(u,set()) for u in range(half))
        assert len(mat)==half
        E.update((u,v) for v,u in mat.items())
    deg=Counter(i for e in E for i in e)
    assert all(deg[i]==k for i in range(n))
    return E

def small_lifts(A,B):
    d=list(map(sum,A));n=60;t=2;r=30;K=3
    inn={v:inner_blowup(r,t,(K-1)*v) for v in set(d)}
    def build(A):
        E=set()
        for i,v in enumerate(d):
            E.update((i*n+a,i*n+b) for a,b in inn[v])
        for i,j in combinations(range(10),2):
            if A[i][j]:E.update((i*n+a,j*n+a) for a in range(n))
        return E
    EA,EB=build(A),build(B)
    for E in [EA,EB]:
        deg=Counter(i for e in E for i in e)
        assert all(deg[i]==K*d[i//n] for i in range(10*n))
    # Independently verify conjugation on all coordinate vectors in sparse arithmetic.
    AA=[[] for _ in range(10*n)];BB=[[] for _ in range(10*n)]
    for E,C in [(EA,AA),(EB,BB)]:
        for i,j in E:C[i].append(j);C[j].append(i)
    def RR(vec):
        out=Counter()
        for u,a in vec.items():
            if u<4*n:
                for g in range(4):
                    v=g*n+u%n
                    out[v]+=a*(1-2*int(u==v))
            else:out[u]+=2*a
        return out
    for u in range(10*n):
        v=RR({u:1});w=Counter()
        for i,c in v.items():
            for j in AA[i]:w[j]+=c
        z=RR(w)
        assert {a:x for a,x in z.items() if x}=={i:4 for i in BB[u]}
    return (10*n,len(EA),len(EB))

if __name__=='__main__':
    E1,F1=graphs(I);E2,F2=graphs(II)
    assert check_one(E1)==(F(1,3),((397,21),(626,21)),F(2,3),F(4,63),[(397,1,2)])
    assert check_one(F1)==(F(1,3),((395,21),(427,24),(596,18),(628,21)),None,None,None)
    assert 596&628==596 and 596&395==0
    assert check_one(E2)==(F(9,25),((355,25),(668,25)),F(9,25),F(36,625),[(355,353,4)])
    assert check_one(F2)==(F(9,25),((364,25),(659,25)),F(47,125),F(47,625),[(659,641,5)])
    for X,Y in [(E1,F1),(E2,F2)]:
        d,p=check_linear(X,Y)
        print("degree sequence / common normalized transition characteristic coefficients:",d,[str(z) for z in p])
        print("exact cuts and optional rate / coefficient:",check_one(X),check_one(Y))
        print("finite bounded-degree lift prototype, 600 exact conjugation columns:",small_lifts(X,Y))
