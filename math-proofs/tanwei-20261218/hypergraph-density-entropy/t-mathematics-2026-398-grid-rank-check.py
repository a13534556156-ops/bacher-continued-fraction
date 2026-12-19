#!/usr/bin/env python3
"""#398B: exact finite 4x4 grid witness, stdlib only."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, combinations
from math import factorial

def latin(r):
    rows=list(permutations(range(r)))
    def extend(L):
        if len(L)==r:
            yield L
            return
        for row in rows:
            if all(all(x!=y for x,y in zip(row,prior)) for prior in L):
                yield from extend(L+[row])
    yield from extend([])

def rank_p(M,p):
    M=[list(row) for row in M]
    R=len(M);C=len(M[0]);k=0
    for j in range(C):
        i=next((i for i in range(k,R) if M[i][j]%p),None)
        if i is None:continue
        M[i],M[k]=M[k],M[i]
        a=pow(M[k][j]%p,-1,p)
        M[k]=[(x*a)%p for x in M[k]]
        for i in range(k+1,R):
            h=M[i][j]%p
            if h:M[i]=[(a-h*b)%p for a,b in zip(M[i],M[k])]
        k+=1
        if k==R:break
    return k

def mat(r,lam,L=None):
    # True color-grid uses lambda_j for row constraint, lambda_i for column.
    # Collapsed Latin color-grid uses lambda_L[i,j] in both.
    M=[[0]*(r*r) for _ in range(4*r)]
    for i in range(r):
        for j in range(r):
            k=i*r+j
            M[2*i][k]=M[2*(r+j)][k]=1
            M[2*i+1][k]=lam[j if L is None else L[i][j]]
            M[2*(r+j)+1][k]=lam[i if L is None else L[i][j]]
    return M

r=4
L=list(latin(r))
assert len(L)==576
fails=[]
out=None
for p in (5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,97):
    for rest in combinations(range(2,p),r-2):
        lam=(0,1)+rest
        h=Counter(rank_p(mat(r,lam,z),p) for z in L)
        if h=={4*r-2:len(L)}:
            out=p,lam,h
            break
        if len(fails)<5:fails.append((p,lam,sorted(h.items())))
    if out:break
assert out,p
p,lam,h=out
rank=rank_p(mat(r,lam),p)
assert rank==4*r-4
# Uncolored finite signed r-uniform pattern densities on r^2 color classes and p labels.
cross=2*factorial(r)**2
collapse=2*r*len(L)
assert cross*p*p>collapse
density=(F(collapse,p**(4*r-2))-F(cross,p**(4*r-4)))/ (r*r)**(r*r)
assert density<0
print("first successful finite field:",out,"grid rank:",rank)
print("earlier coefficient sets with rank-loss:",fails)
print("cross/diagonal color counts:",cross,collapse)
print("exact non-positive witness signed density:",density)
