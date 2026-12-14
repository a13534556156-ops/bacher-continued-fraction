"""T47. Exact finite check for the tetrahedron container.
Enumerates vertex multisets and solves the center constraints by balancing.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as choose
from collections import Counter
zero=F(0); one=F(1)
def L(p):
    x,y,z=p
    return x+z,-x+z,y-z,-y-z
def radius(S):
    h=tuple(max(t) for t in zip(*(L(p) for p in S)))
    r=sum(h)/4
    c=((h[0]-h[1])/2,(h[2]-h[3])/2,(h[0]+h[1]-2*r)/2)
    assert all(max(t)-l==r for t,l in zip(zip(*(L(p) for p in S)),L(c)))
    return r,c
V=[(one,zero,zero),(-one,zero,zero),(zero,one,zero),(zero,-one,zero)]
W=V+[(zero,zero,one/4),(zero,zero,-one/4)]
for pts in (V,W):
    print('vertices',len(pts),'all',radius(pts))
    for k in (2,3,4):
        freq=Counter(radius(S)[0] for S in choose(pts,k))
        print('count',k,'multisets',sum(freq.values()),'largest',max(freq))
        assert max(freq.values())>0 and max(freq)==F(k,4)
    # The off-plane centers required by two planar opposite pairs:
    assert radius(pts[:2])==(one/2,(zero,zero,one/2))
    assert radius(pts[2:4])==(one/2,(zero,zero,-one/2))
    # Three support functionals annihilating f=(1,-1,1)
    def M(p):
        a,b,c,d=L(p)
        return a+c,b,d
    assert M((1,-1,1))==(0,0,0)
    assert tuple(max(z) for z in zip(*(M(p) for p in pts)))==(1,1,1)
    assert all(sum(M(p))==0 for p in pts)
print('all exact checks passed')
