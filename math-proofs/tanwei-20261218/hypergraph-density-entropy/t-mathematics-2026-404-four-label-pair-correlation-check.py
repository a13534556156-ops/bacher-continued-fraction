#!/usr/bin/env python3
"""Exact #404 replay, standard library only."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from collections import Counter
from math import gcd,lcm

P=list(combinations(range(4),2))
C=((0,1),(0,3),(1,2),(2,3))
D=((0,2),(1,3))
T=C+D+D
def ed(x): return tuple(sorted(x))
def star(L): return [(0,1,2,3)]+[ed(p+(4+2*i,5+2*i)) for i,p in enumerate(L)]
S=star(C)

def kernel(A):
    A=[[F(x) for x in row] for row in A]
    n=len(A[0]); piv=[]; k=0
    for j in range(n):
        u=next((u for u in range(k,len(A)) if A[u][j]),None)
        if u is None: continue
        A[u],A[k]=A[k],A[u]
        B=[x/A[k][j] for x in A[k]]
        A[k]=B
        for u in range(len(A)):
            if u!=k and A[u][j]:
                A[u]=[x-A[u][j]*y for x,y in zip(A[u],B)]
        piv.append(j); k+=1
        if k==len(A): break
    if k!=n-1: return None
    z=next(i for i in range(n) if i not in piv)
    x=[0]*n;x[z]=1
    for j,B in zip(piv,A): x[j]=-B[z]
    d=lcm(*(F(y).denominator for y in x)); w=[int(y*d) for y in x]
    g=gcd(*w)
    return tuple(y//g for y in w)

def dot(x,y): return sum(a*b for a,b in zip(x,y))

def facets():
    R=[]
    for k in (2,3,4):
        for A in combinations(range(4),k):
            R.append(tuple(int(set(p)<=set(A)) for p in P)+(k-1,))
    R.append((0,0,0,0,0,0,1))
    X=set()
    for L in combinations(R,6):
        z=kernel(L)
        if z is None: continue
        t=[dot(z,w) for w in R]
        if min(t)<0<max(t): continue
        if min(t)<0: z=tuple(-x for x in z)
        X.add(z)
    Y={tuple(int(i==j) for i in range(7)) for j in range(6)}
    for L in combinations(P,3):
        if len(set().union(*map(set,L)))==4:  # spanning trees on four labels
            Y.add(tuple(-int(q in L) for q in P)+(1,))
    for m1,m2 in combinations(P,2):
        if set(m1)&set(m2): continue
        for d in (m1,m2):
            Y.add(tuple((int(q==d) if q in (m1,m2) else -1) for q in P)+(1,))
    assert len(X)==28 and X==Y
    return len(X)

def role_min(ports,relaxed):
    if relaxed:
        a=lambda v: int(v<4)
        p=lambda x: int(x in C)
    else:
        a=lambda v: 0
        p=lambda x: int(set(x)<=set(range(4)))
    c=lambda e: 3 if e==S[0] else 1
    costs={}
    for E in S:
        costs[E]=min(sum(a(u) for u in E)+c(E)+sum(
            min(sum(a(i) for i in set(F)-set(w))+c(F)-p(w) for F in S if set(w)<=set(F))
            for w in (ed((v[i],v[j])) for i,j in ports)) for v in permutations(E))
    return costs

def hom(G,L):
    cnt=Counter(p for E in G for p in combinations(E,2))
    def choices(v):
        product_=1
        for a,b in L: product_*=2*cnt[ed((v[a],v[b]))]
        return product_
    return sum(choices(v) for E in G for v in permutations(E))

def host(q):
    G=[]
    for E in S:
        for word in product(range(q),repeat=4):
            if (E==S[0] and len(set(word))==1) or (E!=S[0] and word[0]==word[1]):
                G.append(tuple(x*q+w for x,w in zip(E,word)))
    return G

def main():
    assert facets()==28
    Z=role_min(T,False);Y=role_min(T,True)
    assert list(Z.values())==[7]*5 and list(Y.values())==[17]*5
    assert min(role_min(C,False).values())==3
    assert min(role_min(C,True).values())==7
    # Both upper certificates after symmetrization: coordinates (alpha,beta,A,s).
    budget=(4,8,1,4)
    # Average 1/3 core + 2/3 side; replace 7x and -2y using A>=4x-y,A>=3x.
    correct=(F(28,3),F(32,3),F(7,3),F(8))
    assert all(u<=F(7,3)*v for u,v in zip(correct,budget))
    fake=(F(68,7),F(72,7),F(17,7),F(60,7))
    assert all(u<=F(17,7)*v for u,v in zip(fake,budget))
    print('28 exact four-label facets; cycle-aware vs tree-only: 7/3 vs 17/7')
    for q in (2,3,4):
        G=host(q)
        assert len(G)==q+4*q**3
        print('word host q,vertices,edges,hom(S),hom(T):',q,12*q,len(G),hom(G,C),hom(G,T))
    X=[{0,1},{0,2},{0,3},{0,1,2,3},{0,1,2,3}]
    ints=[len(X[i]&X[j]).bit_length()-1 for i,j in combinations(range(5),2)]
    assert ints==[0,0,1,1,0,1,1,1,1,2]
    assert sum(len(A).bit_length()-1 for A in X)-2==5
    print('five-label linear witness: TC 5, shared-coordinate optimum 6')
if __name__=='__main__': main()
