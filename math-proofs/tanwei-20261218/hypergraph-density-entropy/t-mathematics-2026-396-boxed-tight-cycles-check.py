#!/usr/bin/env python3
"""#396 exact replay. Python >=3.9, stdlib only."""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

def dotmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def trace_power(a,n):
    b=[[int(i==j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n&1:
            b=dotmul(b,a)
        n//=2
        if n:
            a=dotmul(a,a)
    return sum(b[i][i] for i in range(len(b)))

def count_cycle(r,l):
    # Exact role-box cover count and literal membership for tight edges.
    n=r*l
    A=set(range(r-1))
    bags=[A | set(range(j,j+r)) for j in range(r-1,n-r+1)]
    def bag_edges(b):
        return set(product(*[sorted(v for v in b if v%r==i) for i in range(r)]))
    def ordered_edge(ws):
        return tuple(sorted(ws,key=lambda x:x%r))
    e={ordered_edge((j+d)%n for d in range(r)) for j in range(n)}
    split={ordered_edge(([r*k+s for s in range(j,r-1)]+[r*k+r-1]+
                         [r*((k+1)%l)+s for s in range(j)]))
           for k in range(l) for j in range(r)}
    assert e==split
    box=set().union(*(bag_edges(b) for b in bags))
    assert e<=box and len(box)==2**(r-2)*((r+1)*l-2*(r-1))
    for x in range(n):
        js=[i for i,b in enumerate(bags) if x in b]
        assert js==list(range(js[0],js[-1]+1))

def kernels(weights,r,q):
    states=tuple(product(range(q),repeat=r-1))
    wk=dict(zip(product(range(q),repeat=r),weights))
    def step(x,y,box):
        if box:
            pos=tuple(product(*zip(x,y)))
        else:
            pos=tuple(y[:i]+x[i:] for i in range(r))
        return sum(prod(wk[a+(z,)] for a in pos) for z in range(q))
    return ([[step(x,y,False) for y in states] for x in states],
            [[step(x,y,True) for y in states] for x in states])

# Two tetrahedral-index roles plus a free apex: target each original stage
# has r weighted edges, the convex completion has 2**(r-1) edges per stage.
def check_host(weights,D,r,q):
    a,b=kernels(weights,r,q)
    p=F(sum(weights),D*q**r)
    assert b==[list(c) for c in zip(*b)]
    def count(mat,l,exponent):
        return F(trace_power(mat,l),q**(r*l)*D**(exponent*l))
    ub=2**(r-1)
    assert F(sum(map(sum,b)),q**(2*r-1)*D**ub)>=p**ub
    ret=0
    for l in (2,3,4,5,6,8,10,16):
        ta,tb=count(a,l,r),count(b,l,ub)
        assert ta>=tb
        assert ta>=p**(2**(r-2)*((r+1)*l-2*(r-1)))
        if l%2==0:
            assert tb>=p**(ub*l)
        ret+=1
    return ret

cases=0
for r in range(2,10):
    for l in range(2,19):
        count_cycle(r,l);cases+=1
checks=sum(check_host(bits,1,3,2) for bits in product(range(2),repeat=8))
rng=Random(396)
for r,q,D,count in ((3,2,7,32),(4,2,4,24),(3,3,5,24)):
    for _ in range(count):
        checks+=check_host([rng.randrange(D+1) for _ in range(q**r)],D,r,q)
# Negative spectral control: W independent of apex, AB support 6-cycle.
es=[(0,0),(1,0),(1,1),(2,1),(2,2),(0,2)]
def compat(e,f):
    (x,y),(u,v)=e,f
    return int(all(p in es for p in ((x,y),(u,y),(x,v),(u,v))))
B=[[compat(e,f) for f in es] for e in es]
alt=[1,-1,1,-1,1,-1]
assert [sum(x*y for x,y in zip(row,alt)) for row in B]==[-x for x in alt]
# Multi-edge separator: equal bags 2x2x2 sharing two full hyperedges.
bb=[tuple(product((0,1),a,b)) for a,b in [((2,3),(4,5)),((2,6),(4,7))]]
assert len(set(bb[0])&set(bb[1]))==2 and len(set(bb[0])|set(bb[1]))==14
# Differing-sized bags: their post-constraint port laws are incompatible.
M=((1,1),(1,0))
d=[sum(x*y for x,y in zip(a,b)) for a,b in product(M,repeat=2)]
assert d==[2,1,1,1]
assert [F(x,sum(d)) for x in d] != [F(x*x,sum(y*y for y in d)) for x in d]
# No running intersection: three bags, each pair shares exactly one
# distinct vertex. The loose triangle is not Sidorenko.
tri=((0,1,3),(4,1,2),(0,5,2))
def w(a,b,c):
    return F(4-a*b-b*c-c*a,8)
t=sum(prod(w(*(s[x] for x in e)) for e in tri)
      for s in product((-1,1),repeat=6))/64
assert t==F(63,512)<F(1,8)
print(f"tight-pattern covers={cases}, weighted exact density checks={checks}")
print("equal-box union edges=14; projected Gibbs port laws (2,1,1,1)/5 and (4,1,1,1)/7")
print("non-PSD eigenvalue -1/9; cyclic three bags loose-triangle density 63/512<1/8")
