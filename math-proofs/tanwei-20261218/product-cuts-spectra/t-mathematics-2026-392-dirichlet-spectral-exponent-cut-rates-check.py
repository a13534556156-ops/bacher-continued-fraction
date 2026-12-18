#!/usr/bin/env python3
"""#392: exact finite cut data and line-separated Decimal shooting controls."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from random import Random

def union_all(SS):
    out=set()
    for S in SS:out|=S
    return frozenset(out)

def subsets(xs,allow0=False):
    xs=list(xs)
    for b in range(0 if allow0 else 1,1<<len(xs)):
        yield frozenset(x for j,x in enumerate(xs) if b>>j&1)

def cuts(m,E,Z):
    V=set(range(len(m))); I=V-set(Z)
    def w(S):return sum(m[x] for x in S)
    def edge(S,T):
        return sum(c for i,j,c in E if (i in S and j in T) or (j in S and i in T))
    def B(S):return edge(S,V-S)
    Isets=list(subsets(I))
    h=min(F(B(A),w(A)) for A in Isets)
    M=[A for A in Isets if B(A)==h*w(A)]
    U=union_all(M)
    assert U in M
    comp=[]
    rem=set(U)
    while rem:
        C={min(rem)}
        q=True
        while q:
            q=False
            for i,j,e in E:
                if i in U and j in U and ((i in C)!=(j in C)):
                    C|={i,j};q=True
        rem-=C
        comp.append(frozenset(C))
    assert all(C in M for C in comp)
    core_rates={}
    for C in comp:
        for A in subsets(C):
            if A!=C:
                c=edge(A,C-A);b=h*w(A)-edge(A,V-C)
                assert c>0
                assert b<=c
                core_rates[C,A]=F(b,c)
    Dk=I-U
    out_rates={}
    for A in subsets(Dk):
        s=edge(A,U)
        v=edge(A,V-(A|U))-h*w(A)
        assert v>s>=0
        out_rates[A]=F(s,v)
    rI=max([F(0)]+list(core_rates.values()))
    rO=max([F(0)]+list(out_rates.values()))
    touch=any(A<B and edge(A,B-A)>0 for A in M for B in M)
    assert (rI==1)==touch
    if not touch:
        assert set(M)=={union_all(A) for A in subsets(comp)}
    assert rO<1
    return (V,I,w,edge,B,h,M,U,comp,core_rates,out_rates,rI,rO)

def energy(m,E,f,p):
    return (sum(c*abs(f[i]-f[j])**p for i,j,c in E),sum(x*y**p for x,y in zip(m,f)))

r=Random(392)
trials=identities=0
for n in range(3,8):
    for j in range(24):
        m=[r.randint(1,5) for _ in range(n)]
        # connected graph with arbitrary extra edges and either one or two grounded vertices.
        E=[(i-1,i,r.randint(1,7)) for i in range(1,n)]
        E += [(i,k,r.randint(1,7)) for i in range(n) for k in range(i+2,n)
              if r.randrange(3)==0]
        Z={0} if j%2==0 else {0,n-1}
        V,I,w,edge,B,h,M,U,comp,R,Ro,rI,rO=cuts(m,E,Z)
        trials+=1
        t=F(1,5)
        for (C,A),z in R.items():
            if z>0:
                cap=edge(A,C-A);b=z*cap
                f=[(1+t) if i in A else F(1) if i in C else F(0) for i in range(n)]
                for p in (2,3):
                    En,Vo=energy(m,E,f,p)
                    assert h*Vo-En==b*((1+t)**p-1)-cap*t**p
                    identities+=1
        for A,z in Ro.items():
            if z>0:
                s=edge(A,U);d=edge(A,V-(A|U))-h*w(A)
                f=[F(1) if i in U else t if i in A else F(0) for i in range(n)]
                for p in (2,3):
                    En,Vo=energy(m,E,f,p)
                    assert h*Vo-En==s*(1-(1-t)**p)-d*t**p
                    identities+=1

# Interior variation has rate 1/3, no dark vertices.
mI=[1,1,1]; EI=[(0,1,1),(0,2,3),(1,2,3)]
XI=cuts(mI,EI,{0})
assert XI[5]==2 and XI[11:]==(F(1,3),0)
# Two mutually detached critical atoms; simultaneous dark vertices beat either alone.
mO=[1,1,1,1,1]
EO=[(0,1,1),(0,2,1),(0,3,F(13,4)),(0,4,F(13,4)),
    (1,3,F(1,2)),(1,4,F(1,2)),(2,3,F(1,2)),(2,4,F(1,2)),(3,4,4)]
XO=cuts(mO,EO,{0})
assert XO[5]==2 and XO[8]==[frozenset({1}),frozenset({2})]
assert XO[11:]==(0,F(4,5))
assert XO[10][frozenset({3})]==F(4,21)==XO[10][frozenset({4})]
# Rho=0, core scales can differ, but the eigenvalue is exactly flat.
XZ=cuts([1,2,3],[(0,1,4),(0,2,6)],{0})
assert XZ[5]==2 and XZ[11:]==(0,0) and len(XZ[6])==3
# Rate 1 exactly in the touching-tie control (the #391 sensitivity result is linear).
XL=cuts([1,1,1],[(0,1,2),(1,2,1)],{0})
assert XL[11:]==(1,0)

# Scalar roots from Euler, not relying on a black-box eigenvalue or optimizer.
with localcontext() as ctx:
    ctx.prec=140
    def root(fun,inc):
        a,b=D(0),D(1)
        while b-a>D(10)**(-128):
            z=(a+b)/2
            if (fun(z)<0)==inc:a=z
            else:b=z
        return (a+b)/2
    for den in [24,48,96,144]:
        ep=D(1)/den
        # f=(1,1-t) on the two-node inner critical atom.
        t=root(lambda x:3*(x**ep)*(1+(1-x)**(-ep))-2,True)
        mass=(1-t)**ep
        d=(1-mass)/(1+mass)
        ratio=d/(ep*(D(1)/3)**den/2)
        assert abs(ratio-1)<D("1e-8")
        # two bright vertex values 1, both dark t.
        v=root(lambda x:(1-x)**ep*(1+x**(-ep))-D(9)/4,False)
        g=1-(1-v)**ep
        ratio2=g/(ep*(D(4)/5)**den)
        assert abs(ratio2-1)<D(".02")
        print("eta=1/",den," scaled inner=",format(ratio,'.12g'),
              ", scaled grouped-exterior=",format(ratio2,'.12g'),sep="")
print("exact rooted network checks / finite trial identities:",trials,identities)
print("internal 1/3; grouped exterior 4/5 vs separate 4/21; exact-flat 0; touching rate 1")
