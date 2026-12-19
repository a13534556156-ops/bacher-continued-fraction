#!/usr/bin/env python3
"""Exact #401 author replay. Standard library; --edges prints the 612-vertex graph."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
import sys

def e(a,b):
    assert a!=b
    return tuple(sorted((a,b)))

def K(n): return set(combinations(range(n),2))
def cyc(n): return {e(j,(j+1)%n) for j in range(n)}
def nb(n,E):
    A=[set() for _ in range(n)]
    for a,b in E:
        assert b not in A[a]; A[a].add(b); A[b].add(a)
    return A

def gadget(r,d):
    h=r-d
    if d%2:
        n=r+3
        D=cyc(n)|{(i,i+n//2) for i in range(h//2)}
        Z=set(range(h//2))|set(range(n//2,n//2+h//2))
    else:
        n=r+4
        s=n-h
        D=cyc(h)|{e(j,(j+2)%h) for j in range(h)}
        D|={(a+h,b+h) for a,b in cyc(s)|{(j,j+s//2) for j in range(s//2)}}
        Z=set(range(h))
    U=K(n)-D
    J=K(r)|{(r+a,r+b) for a,b in U}|{(d+j,r+z) for j,z in enumerate(sorted(Z))}
    return n,D,Z,U,J

def test_gate(r,d):
    n,D,Z,U,J=gadget(r,d)
    A=nb(n,U); C=nb(n,D)
    assert len(Z)==r-d
    assert all(len(A[j])==r-int(j in Z) for j in range(n))
    assert all(A[a]&A[b] for a,b in combinations(range(n),2))
    assert len(D)>(n-r)*max(map(len,C))  # forbids K_r in U
    if not d%2:
        assert max(len(C[j]-Z) for j in range(n))<=3
        assert all(not(C[j]-Z) for j in Z)
    for j,Kj in enumerate(nb(r+n,J)):
        assert len(Kj)==r-int(j<d)
    return n,D,Z,U,J

def build(B,r):
    bv=1+max(max(x) for x in B)
    incidence=[[] for _ in range(bv)]
    for j,(a,b) in enumerate(B):
        incidence[a].append(j); incidence[b].append(j)
    offset=[0]; E=set(); TRI=set()
    for L in incidence:
        k=offset[-1]
        n,_,_,U,J=test_gate(r,len(L))
        E|={(k+a,k+b) for a,b in J}
        TRI|={(k+a,k+b) for a,b in K(r)|{(r+a,r+b) for a,b in U}}
        offset.append(k+r+n)
    for j,(a,b) in enumerate(B):
        E.add(e(offset[a]+incidence[a].index(j),offset[b]+incidence[b].index(j)))
    N=offset[-1]; A=nb(N,E)
    assert all(len(row)==r for row in A)
    assert TRI=={(a,b) for a,b in E if A[a]&A[b]}
    return N,E,offset,incidence

def linear(A,b):
    R=[[F(x) for x in row]+[F(c)] for row,c in zip(A,b)]
    n=len(R)
    for i in range(n):
        j=next(j for j in range(i,n) if R[j][i])
        R[i],R[j]=R[j],R[i]
        p=R[i][i]; R[i]=[x/p for x in R[i]]
        for j in range(n):
            if j!=i:
                p=R[j][i]; R[j]=[x-p*y for x,y in zip(R[j],R[i])]
    return [row[-1] for row in R]

def mul(xs):
    a=1
    for x in xs: a*=x
    return a

def main():
    gate_count=0
    for r in range(7,26,2):
        for d in range(1,r-1):
            if d%2 or r-d>=5:
                test_gate(r,d); gate_count+=1
    # Mixed even and odd degree positive control: P3 x K2 (rung reflection).
    PB=[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)]
    N,E,O,I=build(PB,9)
    reflect=lambda v:(v+3)%6
    def g(x):
        v=next(v for v in range(6) if O[v]<=x<O[v+1])
        t=x-O[v]; w=reflect(v)
        if t<len(I[v]):
            a,b=PB[I[v][t]]
            j=PB.index(e(reflect(a),reflect(b)))
            return O[w]+I[w].index(j)
        return O[w]+t
    assert all(e(g(a),g(b)) in E for a,b in E)
    assert all(g(a)==b for a,b in E if a<O[3]<=b)
    assert (N,len(E))==(130,585)
    # Irregular negative example. Degree counts 2,4,2, all even.
    B=sorted((e(a,b) for a,b in (
        (5,0),(5,1),(5,2),(5,3),(5,4),(4,1),(4,2),(4,3),(4,7),
        (0,3),(1,2),(0,6))))
    N,E,_,I=build(B,7)
    assert (N,len(E))==(136,476)
    D=tuple(map(len,I)); assert Counter(D)=={1:2,3:4,5:2}
    deg=(1,3,5); v={1:(F(1),F(1)),3:(F(1),F(0)),5:(-F(1,2),F(1))}
    t=mul(sum(a*b for a,b in zip(v[D[u]],v[D[w]]))/2 for u,w in B)
    assert t==-F(5,2**22)
    # Joint moment realization on 2 rows x 9 columns; exact contraction.
    cols=[]; powers=[[2**(j*d) for j in range(len(deg))] for d in deg]
    for h in deg:
        rhs=[int(d==h) for d in deg]
        for j,c in enumerate(linear(powers,rhs)):
            a=2**j*(1 if c>0 else -1)
            cols.append((abs(c),tuple(a*x for x in v[h])))
    assert len(cols)==9
    L=sum(w for w,_ in cols)
    moments={}
    for d in deg:
        for k in range(d+1):
            z=sum(w/L*a**(d-k)*b**k for w,(a,b) in cols)
            assert z==v[d][0]**(d-k)*v[d][1]**k/L
            moments[d,k]=z
    t_direct=sum(mul(moments[D[i],sum(X[j] for j in I[i])] for i in range(8))
                 for X in product(range(2),repeat=12))/2**12
    assert t_direct==t/L**8<0
    J=abs(t)/2**(21*24)
    k=1
    while 3**k*J<=len(E)**len(E): k+=1
    print('auxiliary gates:',gate_count,'; mixed-parity true positive control:',130,585)
    print('degree counts:',dict(Counter(D)),'tensor contraction:',t)
    print('9-column joint-moment normalizer:',L,'; 4096-term asymmetric sign:',t_direct<0)
    print('regularized graph:',N,len(E),'; 1-subdivision:',N+len(E),2*len(E),
          '; F3 guard coordinates:',k)
    if '--edges' in sys.argv:
        print('small original edge list:',B)
        print('regularized edge list:',sorted(E))
        print('regularized subdivision edge list:',sorted((x,N+j) for j,(a,b) in enumerate(sorted(E)) for x in (a,b)))
if __name__=='__main__': main()
