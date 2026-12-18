#!/usr/bin/env python3
"""TV #379 replay. Python stdlib only, no external certificate data."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import random


def params(d, k):
    return sum(comb(d - 1, j) for j in range(k - 1)), comb(d - 2, k - 2), 2*k - d


def threshold(d):
    n = d-1
    j, b, c = 0, 1, 1
    while (n-j)*b >= c:
        previous = (n-j)*b-c
        j += 1
        b = b*(n-j+1)//j
        c += b
    k = j+1
    return k, previous, b


def layer(d,k):
    return tuple(sum(1<<i for i in A) for A in combinations(range(d),k))


def solve(H, b):
    n = len(b)
    M = [list(map(Q,row))+[Q(y)] for row,y in zip(H,b)]
    for i in range(n):
        p = next(j for j in range(i,n) if M[j][i])
        M[i],M[p] = M[p],M[i]
        a = M[i][i]
        M[i] = [x/a for x in M[i]]
        for j in range(n):
            if j != i and M[j][i]:
                u = M[j][i]
                M[j] = [x-u*y for x,y in zip(M[j],M[i])]
    return [row[-1] for row in M]


def detsign(A):
    M = [list(map(Q,row)) for row in A]
    n = len(M)
    s = 1
    for i in range(n):
        p = next((j for j in range(i,n) if M[j][i]),None)
        if p is None:
            return 0
        if p != i:
            M[i], M[p] = M[p], M[i]
            s = -s
        q = M[i][i]
        s *= 1 if q>0 else -1
        for j in range(i+1,n):
            if M[j][i]:
                t = M[j][i]/q
                for k in range(i+1,n):
                    M[j][k] -= t*M[i][k]
                M[j][i] = 0
    return s


def sign(q):
    return (q>0)-(q<0)


def certificate(d,k,E):
    F,b,h = params(d,k)
    G = [[sum((x & ((1<<i)|(1<<j))) == ((1<<i)|(1<<j)) for x in E)
          for j in range(d)] for i in range(d)]
    e = [G[i][i] for i in range(d)]
    M = [[b+e[i]-2*G[i][j]-(F+b)*(i==j) for j in range(d)] for i in range(d)]
    H = [[(F+b)*(i==j)+2*G[i][j] for j in range(d)] for i in range(d)]
    p = [e[i]-e[-1] for i in range(d-1)]
    R = [[H[i][j]-H[i][-1]-H[-1][j]+H[-1][-1] for j in range(d-1)]
         for i in range(d-1)]
    q = Q((d-1)*b-F) - Q(h*k*len(E),d) + Q(2*k*h,d)*sum(x*y for x,y in zip(p,solve(R,p)))
    return q,M,e


def explicit(d,k,E,M):
    full = (1<<d)-1
    for i,row in enumerate(M):
        B = {x for x in range(full+1) if not (x>>i&1)
             or x.bit_count()>=k+1 or (x.bit_count()==k and x not in E)}
        assert row == [sum(2*(x>>j&1)-1 for x in B) for j in range(d)]


def cyclic_orbits(d,k):
    full=(1<<d)-1
    rest=set(layer(d,k))
    while rest:
        x=min(rest)
        y=x
        orb=set()
        while y not in orb:
            orb.add(y)
            y=((y<<1)&full)|(y>>(d-1))
        rest-=orb
        yield orb


def stitched_control():
    d,k=5,4
    oldfull = (1<<d)-1
    bottom = {0} | (set(layer(d,k))-{15}) | {oldfull}
    weights = [10,10,10,10,15]
    m = sum(weights)
    tagfull = (1<<m)-1
    A = set(bottom)
    A |= {tagfull<<d | x for x in range(oldfull+1)}
    t=0
    for i,L in enumerate(weights):
        B = {x for x in range(oldfull+1) if not (x>>i&1) or x in bottom}
        for _ in range(L):
            mask=(tagfull^(1<<t))<<d
            A.update(mask|x for x in B)
            t+=1
    assert t==m and all((x|y) in A for x in A for y in A)
    freq = [sum(x>>i&1 for x in A) for i in range(d)]
    assert all(2*f < len(A) for f in freq)
    return len(A),freq


def replay():
    count, strict = 0, 0
    rng = random.Random(379)
    examples={}
    for d,k in [(5,4),(6,4),(7,5),(8,6),(9,6),(10,7),(11,7),(12,8)]:
        C=layer(d,k)
        k2,A,b=threshold(d)
        assert k2==k
        _,_,h=params(d,k)
        t0=d*A//(h*k)+1
        tests=[set(C),set(),{C[0]}]
        for t in sorted(set(range(max(1,t0-2),min(len(C),t0+2))) | {len(C)//2}):
            tests.extend([set(C[:t]),set(C[-t:])])
            tests.extend(set(rng.sample(C,t)) for _ in range(6))
        if d==6:
            tests.extend(set(E) for E in combinations(C, t0))
        O=set()
        for orbit in cyclic_orbits(d,k):
            O |= orbit
            if len(O)>=t0:
                tests.append(O)
                assert len(O)<t0+d
                break
        for E in tests:
            q,M,e=certificate(d,k,E)
            explicit(d,k,E,M)
            assert all(M[i][j]>=0 for i in range(d) for j in range(d) if i!=j)
            assert sign(q)==((-1)**(d-1))*detsign(M)
            base=Q(A)-Q(h*k*len(E),d)
            assert q>=base and (q==base)==(len(set(e))==1)
            if q<0:
                lam=solve([[-M[j][i] for j in range(d)] for i in range(d)],[1]*d)
                assert all(x>0 for x in lam)
                assert all(sum(lam[i]*M[i][j] for i in range(d))==-1 for j in range(d))
                strict+=1
            if base<0<=q:
                examples[d,k,len(E),False]=(sorted(E),q)
            if q<0:
                examples[d,k,len(E),True]=(sorted(E),q)
            count+=1
    for key in examples:
        d,k,t,success=key
        if not success and (d,k,t,True) in examples:
            print("same number, different one-bit outcome",key,examples[key],examples[d,k,t,True])
            break
    print("exact matrix/subcube checks",count,"strict nonFC tests",strict)
    print("true stitched control",stitched_control())

    # d=8: t=3 uniformly detectable, t=2 never detectable via this test.
    d,k=8,6
    C=layer(d,k)
    tested3=tested2=0
    for E in combinations(C,3):
        q,M,e=certificate(d,k,set(E))
        assert q<0
        tested3+=1
    for E in combinations(C,2):
        q,M,e=certificate(d,k,set(E))
        assert q>=0
        tested2+=1
    print("d8 boundary control", tested3,tested2)

    selected={96:8239,121:9718,371:9963,993:9977,1536:9984}
    for d in range(95,2001):
        k,A,b=threshold(d)
        F,beta,h=params(d,k)
        assert h>0 and A==(d-1)*beta-F and 0<=A<h*b
        N=comb(d,k)
        assert N*k==d*b
        L=max(1,N-d*A//(k*h)-d+1)
        if d in selected:
            assert 10000*L>selected[d]*N
            with localcontext() as ctx:
                ctx.prec=18
                print("d,k,theta,lower_ratio",d,k,Decimal(A)/Decimal(h*b),Decimal(L)/Decimal(N))
    print("all exact checks passed")


if __name__ == "__main__":
    replay()
