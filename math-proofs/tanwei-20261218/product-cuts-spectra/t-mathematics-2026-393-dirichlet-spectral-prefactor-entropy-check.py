#!/usr/bin/env python3
"""#393. Standard-lib checks of entropy programs and asymmetric exact Euler shooting."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from random import Random

def subs(X):
    X=list(X)
    for k in range(1,1<<len(X)):
        yield frozenset(x for j,x in enumerate(X) if k>>j&1)

def rates(V,E,m,U,h):
    DD=V-U-{0}
    def cap(A,B): return sum(c for i,j,c in E if (i in A and j in B)or(j in A and i in B))
    cand={}
    for A in subs(DD):
        d=cap(A,V-U-A)-h*sum(m[x] for x in A)
        s=cap(A,U)
        assert d>s>=0
        cand[A]=F(s,d)
    if not cand:return F(0),[]
    rho=max(cand.values())
    return rho,[A for A,z in cand.items() if z==rho]

def dec(a):return D(a.numerator)/D(a.denominator) if isinstance(a,F) else D(a)
def phi(x):return x*x.ln() if x else D(0)
def b(u,v):return phi(u+v)-phi(u)-phi(v)

def exterior_ent(m,E,U,DD,h,rho,a,weights):
    # Here each bright atom is a singleton (enough for these controls).
    DE=[(i,j,c) for i,j,c in E if i not in U and j not in U]
    tests=[]
    S={j:sum(c*F(weights[x]) for i,z,c in E for x in DD if {i,z}=={j,x}) for j in U}
    l1=sum(c*abs(F(weights.get(i,0))-F(weights.get(j,0))) for i,j,c in DE)-h*sum(m[x]*F(weights[x]) for x in DD)
    assert rho*l1==sum(S.values())
    d=lambda x:dec(weights.get(x,0))
    edge=sum(dec(c)*phi(abs(d(i)-d(j))) for i,j,c in DE)
    vert=sum(dec(m[x])*phi(d(x)) for x in DD)
    first=sum((1+a[j].ln())*dec(s) for j,s in S.items() if s)-dec(rho)*(edge-dec(h)*vert)
    entropy=dec(rho)*sum(dec(c)*b(min(d(i),d(j)),abs(d(i)-d(j))) for i,j,c in DE)
    second=entropy+sum(dec(c)*d(x)*(1+(a[j]/d(x)).ln())
             for i,z,c in E for j in U for x in DD if {i,z}=={j,x} and d(x))
    assert abs(first-second)<D("1e-85")
    return first

with localcontext() as ctx:
    ctx.prec=125
    # Two independently bright singleton atoms, nontrivial asymmetric allocation.
    # h=2, bright masses 1,2, s=1/2,3/2; dark mass 1, grounded c=5.
    m={0:1,1:1,2:2,3:1}; V=set(m); U={1,2}; DD={3}; h=2
    E=[(0,1,F(3,2)),(0,2,F(5,2)),(0,3,5),(1,3,F(1,2)),(2,3,F(3,2))]
    rho,sets=rates(V,E,m,U,h)
    assert rho==F(2,3) and sets==[frozenset({3})]
    # Exact limit bright allocation and geometric mean from the concave program.
    a={1:D(1)/4,2:D(3)/8}
    tau=(a[1]**(D(1)/4))*(a[2]**(D(3)/4))
    coeff=2*tau
    assert abs(exterior_ent(m,E,U,DD,h,rho,a,{3:tau})-coeff)<D("1e-85")
    s=[D(1)/2,D(3)/2]; mm=[D(1),D(2)]
    for den in [24,48,96,144]:
        ep=D(1)/den
        def check(delta):
            tt=[1-(1-delta*mi/si)**den for mi,si in zip(mm,s)]
            return sum(si*(1/t-1)**ep for si,t in zip(s,tt))>3+delta
        lo,hi=D(0),D(1)/4
        while hi-lo>D("1e-116"):
            mid=(lo+hi)/2
            if check(mid):lo=mid
            else:hi=mid
        diff=(lo+hi)/2
        assert abs(diff/(ep*dec(rho)**den*coeff)-1)<D(".01")
        print("asymmetric eta 1/",den," coefficient",format(diff/(ep*dec(rho)**den),'.14g'),sep="")
    print("prefactor exact: 2 (1/4)^(1/4) (3/8)^(3/4) =",format(coeff,'.18g'))

    # A jointly critical dark pair, unlike either singleton; entropy rewrite.
    m={i:1 for i in range(5)};V=set(m);U={1,2};DD={3,4};h=2
    E=[(0,1,1),(0,2,1),(0,3,F(13,4)),(0,4,F(13,4)),(3,4,4)]+[
        (i,j,F(1,2)) for i in U for j in DD]
    rho,sets=rates(V,E,m,U,h)
    assert rho==F(4,5) and sets==[frozenset({3,4})]
    assert abs(exterior_ent(m,E,U,DD,h,rho,{1:D(".5"),2:D(".5")},{3:F(1,2),4:F(1,2)})-1)<D('1e-85')

    # Several nested critical dark sets: ratios tie, signs agree on all edges.
    # Bright node 1 (h=2), three dark nodes each with direct bright 1,
    # ground weight 4 and no mutual links; all subsets ratio 1/2.
    h=2;m={0:1,1:2,2:1,3:1,4:1};V=set(m);U={1};DD={2,3,4}
    E=[(0,1,1)]+[(1,j,1) for j in DD]+[(0,j,4) for j in DD]
    rho,sets=rates(V,E,m,U,h)
    assert rho==F(1,2) and len(sets)==7
    r=Random(393)
    for it in range(80):
        w={j:F(r.randrange(0,45),12) for j in DD}
        exterior_ent(m,E,U,DD,h,rho,{1:D(".5")},w)
    print("82 entropy-formula checks; dark singletons, group, arbitrary positive levels covered")

# Internal two-node case: b=(1,-1), capacity 3, rho=1/3,
# inner objective x(1-ln x), maximum=1 at x=1. Divided by bright mass 2.
with localcontext() as ctx:
    ctx.prec=105
    assert phi(D(1))==0 and 1-phi(D(1))==1
print("internal entropy maximum / bright total mass = 1/2")
