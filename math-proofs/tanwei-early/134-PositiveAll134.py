#!/usr/bin/env python3
"""Exact certificate: #134 fixed bad-prime costs and ten published RHS values."""
from fractions import Fraction as Q
from itertools import product
from math import gcd

def short_ln(x):
    assert 1 <= x <= 2
    y = (x-1)/(x+1)
    p = 2*sum((y**(2*i+1)/Q(2*i+1) for i in range(16)), Q())
    return p,p+2*y**33/(33*(1-y*y))

def ln(x):
    x=Q(x)
    assert x>0
    if x<1:
        lo,hi=ln(1/x)
        return -hi,-lo
    k=0
    while x>2:
        x/=2
        k+=1
    lo,hi=short_ln(x)
    l2,h2=short_ln(Q(2))
    return lo+k*l2,hi+k*h2

def qmul(q, bounds): return tuple(sorted((q*bounds[0],q*bounds[1])))
def sum_bounds(*args): return sum(a for a,b in args),sum(b for a,b in args)

B=Q(73,5000)
g=Q(1,3)+B
L2,L3=ln(2),ln(3)
GAMMA_LO=Q(241509,100000) # proven in the Beal preprint's computation subsection
def delta(e,c):
    e,c=Q(e),Q(c)
    return qmul(Q(2,3),sum_bounds(ln(Q(9,8)),qmul(-Q(1,4),ln(Q(4,3))),ln(1-(e/c)**2)))

checks={
 "good prime slack":delta(1,Q(13,2))[0]-B,
 "2 net addition below zero":g-Q(15,2)*(B-delta(2,Q(15,2))[0]),
 "3 measured residual below unmeasured":Q(1,4)-Q(3,2)*g+Q(1,2)-5*(B-delta(1,5)[0]),
}
# A + (ln 3)/4 = 4 ln 2 - ln 3 - Gamma/2.
C=4*L2[1]-L3[0]-GAMMA_LO/2
checks["C below .467"] = Q(467,1000)-C
checks["93 bits above .470"] = Q(93,2)*B*L2[0]-Q(47,100)
for descr,eps in checks.items():
    assert eps>0,descr
    print(descr, "positive exact; display gap", float(eps))
print("upper bound C ~",float(C))

# (a,b,c,p,q,r) for Table 1.2, paired left-to-right reading order.
table=((1,2,3,8,3,2),(33,1549034,15613,8,2,3),(2,7,3,5,2,4),
       (1414,2213459,65,3,2,7),(7,13,2,3,2,9),(9262,15312283,113,3,2,7),
       (2,17,71,7,3,2),(17,76271,21063928,7,3,2),(3,11,122,5,4,2),
       (43,96222,30042907,8,3,2))
for a,b,c,p,q,r in table:
    X=a**p;Y=b**q;Z=c**r
    assert X+Y==Z and gcd(X,Y)==1
    assert 1<Z<16**13==2**52
    assert not any(d**n==Z for d,n in product(range(2,16),range(13,53)))
    print("Table 1.2 rhs",Z,"excludes n>=13")
for x,y,z,n in [(2213459,1414,65,7),(15312283,9262,113,7),(13,7,2,9)]:
    assert x*x+y**3==z**n and gcd(x,y)==1
print("Three retained positive quadruples check exactly.")
