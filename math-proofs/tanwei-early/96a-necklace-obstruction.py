#!/usr/bin/env python3
"""Exact two/three-copy obstruction certificate,  探微. No external libraries."""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
if not __debug__:raise RuntimeError("Do not disable assertions.")
@lru_cache(None)
def pos(x):
    # -ln x for positive rational x <= 1, after x -> 2^k x in (1/2,1]
    assert 0<x<=1
    k=0
    while 2*x<1:
        k+=1;x*=2
    q=(1-x)/(1+x)
    n=28
    z=2*sum(q**j/j for j in range(1,2*n,2))
    u=z+2*q**(2*n+1)/((2*n+1)*(1-q*q))
    if k:
        l,h=pos(F(1,2));z+=k*l;u+=k*h
    # round outwards so denominators stay small
    return (F((z*B).__floor__(),B),F((u*B).__ceil__(),B))
B=10**24
def add(*terms):
    return tuple(sum(c*I[j if c>=0 else 1-j] for c,I in terms) for j in (0,1))
def entropy(ps):
    l,h=pos(F(1,2))
    a,b=add(*[(p,pos(p)) for p in ps if p])
    return (a/h,b/l)
def binh(p):
    return entropy([p,1-p])
def score(rows):
    assert len(rows)==8
    den=sum(m for c,d,m in rows[0])
    atoms=Counter()
    for i,row in enumerate(rows):
        assert sum(m for c,d,m in row)==den
        for c,d,m in row:
            assert isinstance(m,int) and m>0
            atoms[(i//2,(i+1)//2%4,c,d)]+=F(m,8*den)
    def h(*coords):
        C=Counter()
        for a,p in atoms.items():
            C[tuple(a[j]for j in coords)]+=p
        return entropy(C.values())
    def cond(j):
        return add((1,h(0,j)),(1,h(1,j)),(-1,h(j)),(-1,h(0,1,j)))
    return cond(2),cond(3),add((1,h(2)),(1,h(3)),(-1,h(2,3)))
def show(x):
    D=10**10
    return [(x[0]*D).__floor__(),(x[1]*D).__ceil__()]
goal=add((1,(1,1)),(-1,binh(F(9,20))))
print("All displayed endpoints have denominator 10^10")
print("1-h2(.45)",show(goal))
r=[
 [(1,1,5),(3,1,15)],[(0,1,5),(2,1,15)],
 [(0,1,8),(2,0,12)],[(0,0,12),(2,2,8)],
 [(0,2,15),(2,2,5)],[(1,2,15),(3,2,5)],
 [(1,0,12),(3,2,8)],[(1,1,8),(3,0,12)]]
x,y,z=score(r)
t=F(17,40)
a=add((F(1,3),x),(F(1,3),y),(F(1,3),(t,t)))
b=add((F(2,3),z),(F(1,3),(1,1)),(-F(1,3),binh(t)))
assert a[1]<F(9,20) and b[1]<goal[0]
print("one copy:",show(x),show(y),show(z))
print("three-copy diagonal:",show(a),show(b))

R=[[[1,0,6],[2,2,7],[4,0,4],[4,3,7],[5,1,3],[5,2,2],[5,3,3]],[[1,2,8],[1,3,12],[4,1,8],[4,2,4]],[[0,2,9],[0,3,8],[1,1,15]],[[0,1,20],[0,3,5],[6,2,7]],[[0,0,7],[6,1,20],[6,3,5]],[[3,1,16],[6,0,8],[6,3,8]],[[2,1,11],[3,0,8],[3,3,13]],[[2,0,8],[2,1,3],[2,3,13],[3,2,6],[5,0,2]]]
x2,y2,z2=score(R)
a2=add((F(1,2),x2),(F(1,2),y2))
assert a2[1]<F(9,20) and z2[1]<goal[0]
print("second one copy:",show(x2),show(y2),show(z2))
print("two-copy diagonal:",show(a2),show(z2))
