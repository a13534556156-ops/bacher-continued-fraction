#!/usr/bin/env python3
"""#405 exact Hermitian point graphs and line-deletion moments, standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
import sys

def field(p):
    # F_(p^2) as a+b u. u^2=d for odd primes; u^2=u+1 for p=2.
    n=p*p
    v={x*x%p for x in range(1,p)}
    d=next((x for x in range(1,p) if x not in v),1)
    add=[[((a%p+b%p)%p)+p*((a//p+b//p)%p) for b in range(n)] for a in range(n)]
    mul=[]
    for a in range(n):
        c,e=a%p,a//p; row=[]
        for b in range(n):
            f,g=b%p,b//p
            row.append((c*f+d*e*g)%p+p*((c*g+e*f+(e*g if p==2 else 0))%p))
        mul.append(row)
    con=[0]*n
    for a in range(n):
        x=1
        for _ in range(p): x=mul[x][a]
        con[a]=x
    return add,mul,con

def geometry(p):
    s=p*p
    ad,mu,cs=field(p)
    def h(u,v): return ad[ad[mu[u[0]][v[2]]][mu[u[1]][v[3]]]][ad[mu[u[2]][v[0]]][mu[u[3]][v[1]]]]
    V=[]; U=[]
    for i in range(4):
        for y in product(range(s),repeat=3-i):
            a=(0,)*i+(1,)+y
            b=tuple(cs[x] for x in a)
            if h(a,b)==0: V.append(a); U.append(b)
    n=len(V); A=[0]*n; bits=[1<<i for i in range(n)]
    for i,a in enumerate(V):
        for j in range(i):
            if h(a,U[j])==0: A[i]|=bits[j]; A[j]|=bits[i]
    d=p*p*(p+1)
    l=p*p-1; m=p+1
    assert n==(p*p+1)*(p**3+1)
    assert all(a.bit_count()==d for a in A)
    L=set();H4=0;H3=0
    for i,row in enumerate(A):
        H4+=row.bit_count()**2
        for j in range(i):
            c=row&A[j]; k=c.bit_count(); adj=row&bits[j]
            assert k==(l if adj else m)
            H4+=2*k*k
            if adj:
                H3+=2*k
                L.add(c|bits[i]|bits[j])
    L=sorted(L)
    assert all(z.bit_count()==p*p+1 for z in L)
    assert len(L)==(p+1)*(p**3+1)
    assert H3==n*d*l and H4==n*(d*d+d*l*l+(n-1-d)*m*m)
    return n,A,L,H3,H4

def moment(p,j):
    n=(p*p+1)*(p**3+1);d=p*p*(p+1);l=p*p-1;h=p+1
    total=(p+1)*(p**3+1)
    def b(i): return F(comb(j,i),comb(total,i))
    # Returns triangle HOM count (deterministic) and expected 4-cycle HOM count.
    C4=p**4*(h*b(1)+h*(h-1)*b(2))+d*l*l*b(1)+(n-1-d)*(h*b(2)+h*(h-1)*b(4))
    return j*(p*p+1)*p*p*(p*p-1),n*C4

def mask_vertices(x):
    while x:
        t=x&-x
        yield t.bit_length()-1
        x-=t

def exhaustive_tiny(L,j):
    M=[[(i,bits^(1<<i)) for i in mask_vertices(bits)] for bits in L]
    tot=0; best=None
    for I in combinations(range(len(L)),j):
        A={}
        for k in I:
            for i,B in M[k]:
                A[i]=A.get(i,0)|B
        rows=list(A.values())
        q=sum((a&b).bit_count()**2 for a in rows for b in rows)
        tot+=q
        if best is None or q<best[0]: best=(q,I)
    return F(tot,comb(len(L),j)),best

def main():
    for q in (2,3,5):
        n,A,L,H3,H4=geometry(q)
        assert moment(q,len(L))==(H3,H4)
        print('q,n,lines,hom3,hom4:',q,n,len(L),H3,H4)
        if q==2:
            tri,expected=moment(q,4)
            direct,best=exhaustive_tiny(L,4)
            assert expected==direct and best[0]<=expected
            print('all 17550 four-line subgraphs: hom3,mean hom4,min hom4:',
                tri,expected,best[0])
        if '--edges' in sys.argv and q==2:
            print('q=2 exact edge list:',[(i,j) for i,a in enumerate(A)
                for j in mask_vertices(a) if i<j])
    print('exact arithmetic and every original codegree verified')
if __name__=='__main__': main()
