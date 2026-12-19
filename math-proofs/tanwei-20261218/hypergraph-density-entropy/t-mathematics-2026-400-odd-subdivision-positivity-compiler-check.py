#!/usr/bin/env python3
"""Exact author replay for #400. Standard library. Optional --edges prints the example."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import sys

def e(a,b):
    assert a!=b
    return tuple(sorted((a,b)))

def kn(n):
    return set(combinations(range(n),2))

def kb(d):
    return [(a,b) for a in range(d) for b in range(d,2*d)]

def nb(n,E):
    A=[set() for _ in range(n)]
    for a,b in E:
        assert b not in A[a]
        A[a].add(b); A[b].add(a)
    return A

def gadget(d):
    if d%2: return d,kn(d),d,set()
    r=d+1
    missing={(0,1),(0,2)}|{(i,i+1) for i in range(3,r+2,2)}
    U={(a+r,b+r) for a,b in kn(r+2)-missing}
    return 2*r+2,kn(r)|U|{(d,r)},r,U

def build(n,B,d):
    q,J,r,_=gadget(d)
    E={(q*v+a,q*v+b) for v in range(n) for a,b in J}
    k=[0]*n
    for a,b in B:
        assert a!=b
        h=e(q*a+k[a],q*b+k[b])
        assert h not in E
        E.add(h); k[a]+=1; k[b]+=1
    assert k==[d]*n
    return n*q,E,r

def sizes(A):
    R=set(range(len(A))); S=Counter()
    while R:
        stack=[R.pop()]; k=0
        while stack:
            v=stack.pop(); k+=1
            fresh=A[v]&R
            stack.extend(fresh); R-=fresh
        S[k]+=1
    return S

def check(n,B,d):
    N,E,r=build(n,B,d)
    q,J,_,U=gadget(d)
    A=nb(N,E)
    assert r%2 and all(len(row)==r for row in A)
    tri={(a,b) for a,b in E if A[a]&A[b]}
    assert tri=={(q*v+a,q*v+b) for v in range(n) for a,b in kn(r)|U}
    assert sizes(nb(N,tri))==({r:n,r+2:n} if U else {r:n})
    if U:
        C=nb(q,U)
        assert all(C[a]&C[b] for a,b in combinations(range(r,q),2))
        assert len(C[r])==r-1 and all(len(C[j])==r for j in range(r+1,q))
    return N,E,r

def rank(A,p):
    A=[[x%p for x in row] for row in A]
    h=0
    for c in range(len(A[0])):
        j=next((i for i in range(h,len(A)) if A[i][c]),None)
        if j is None: continue
        A[j],A[h]=A[h],A[j]
        inv=pow(A[h][c],-1,p)
        for i in range(h+1,len(A)):
            a=A[i][c]*inv%p
            if a: A[i]=[(x-a*z)%p for x,z in zip(A[i],A[h])]
        h+=1
    return h

def grid(L):
    lam=(0,1,2,4); M=[]
    for v in range(8):
        A=[0]*16; B=[0]*16
        for h in range(4):
            i,j=(v,h) if v<4 else (h,v-4)
            A[4*i+j]=1; B[4*i+j]=lam[L[i][j] if L is not None else h]
        M.extend((A,B))
    return M

def main():
    for d in range(3,15):
        check(2*d,kb(d),d)
        check(d+1,sorted(kn(d+1)),d)
        check(2,[(0,1)]*d,d)
    n,E,r=check(8,kb(4),4); m=len(E)
    assert (n,m,r)==(96,240,5)
    # Fixed-port K4 prism: genuine positive control by the rung reflection.
    B=sorted(kn(4))+[(a+4,b+4) for a,b in sorted(kn(4))]+[(a,a+4) for a in range(4)]
    _,P,_=build(8,B,4); q=gadget(4)[0]
    def inv(v): return ((v//q)^4)*q + v%q
    assert all(e(inv(a),inv(b)) in P for a,b in P)
    assert all(inv(a)==b for a,b in P if (a//q<4)!=(b//q<4))
    # Validate small base witness from exact ranks, with no imported data.
    Ls=(L for L in product(list(permutations(range(4))),repeat=4)
        if all(len(set(c))==4 for c in zip(*L)))
    ranks=Counter(rank(grid(L),7) for L in Ls)
    assert ranks=={14:576} and rank(grid(None),7)==12
    t=Fraction(8*576,16**16*7**14)-Fraction(1152,16**16*7**12)
    assert t==Fraction(-405,97742245701018533213480419328)
    # Explicit uniform-map error budget for a guard over F_3^k.
    delta=abs(t)*Fraction(1,112**(8*4*10)); k=1
    while 3**k*delta <= m**m: k+=1
    assert 3**(k-1)*delta <= m**m < 3**k*delta
    U=gadget(4)[3]; c=0
    for L in permutations(range(6,12)):
        f=dict(zip(range(5,12),(5,)+L))
        c+=({e(f[a],f[b]) for a,b in U}==U)
    assert c==16 and 8*576>=1152
    print('36 exact graph gates; K4-prism genuine positive control')
    print('grid 4x4 inflated V,E,r:',n,m,r,'; subdivision:',n+m,2*m)
    print('base folded ranks:',dict(ranks),'true rank: 12; density:',t)
    print('pure cut polynomial common factor:',c**8,'; F_3 guard coordinates:',k)
    if '--edges' in sys.argv:
        print('edge list of G:',sorted(E))
        print('edge list of subdivision:',sorted((w,n+i) for i,(a,b) in enumerate(sorted(E)) for w in (a,b)))
if __name__=='__main__': main()
