#!/usr/bin/env python3
"""#394 author replay: exact entropy marginals, a finite sparse host, and missing-port control."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import product, combinations
from collections import defaultdict
from random import Random
from math import prod

C4=((0,0),(0,1),(1,0),(1,1))
# First C4 core roles AB, second C4 core roles AC, an ear on BC.
HP=((0,2,4),(0,3,5),(1,2,6),(1,3,7),
    (0,10,9),(8,11,4),(8,12,9),(13,11,4))
HP_N=14
ROLE={0:0,1:0,8:0,13:0,2:1,3:1,10:1,11:1,12:1,4:2,5:2,6:2,7:2,9:2}
HM=HP[:4]+((1,8,4),) # new second role vertex 8, with absent port (1,4)
assert all(tuple(ROLE[x] for x in e)==(0,1,2) for e in HP)
assert all(len(set(x)&set(y))<=1 for x,y in combinations(HM,2))
assert set(HM[0])&set(HM[2])=={2}
assert set(HM[0])&set(HM[-1])=={4}
assert set(HM[2])&set(HM[-1])=={1}

def shadow(H):
    return {tuple(sorted(p)) for e in H for p in combinations(e,2)}
def indep(T):
    ED=shadow(HP)
    return set(combinations(sorted(T),2))&ED
assert indep([0,1,2,3])=={(0,2),(0,3),(1,2),(1,3)}
assert indep([0,8,4,9])=={(0,4),(0,9),(4,8),(8,9)}

# Exact conditional-copy lift for C4: arbitrary rational target pair law.
def c4couple(P):
    PX=[sum(P[a,b] for b in range(2)) for a in range(2)]
    Q0={(a,b,c):P[a,b]*P[a,c]/PX[a] if PX[a] else F(0)
        for a,b,c in product(range(2),repeat=3)}
    Y={(b,c):sum(Q0[a,b,c] for a in range(2)) for b,c in product(range(2),repeat=2)}
    Q={(a,A,b,c):Q0[a,b,c]*Q0[A,b,c]/Y[b,c] if Y[b,c] else F(0)
       for a,A,b,c in product(range(2),repeat=4)}
    assert sum(Q.values())==1
    for i,j in product(range(2),range(2,4)):
        assert {(a,b):sum(z for x,z in Q.items() if (x[i],x[j])==(a,b))
                for a,b in product(range(2),repeat=2)}==P
    return Q

def dec(x):return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)
def dkl(Q,base):
    return sum(dec(p)*(dec(p)/dec(base[X])).ln() for X,p in Q.items() if p)
def marginal(P,indices):
    O=defaultdict(F)
    for X,p in P.items():O[tuple(X[i] for i in indices)]+=p
    return dict(O)

r=Random(394)
ncheck=0
with localcontext() as ctx:
    ctx.prec=70
    for rep in range(44):
        bw=[r.randrange(0,14) for _ in range(8)]
        if not sum(bw):continue
        P=dict(zip(product(range(2),repeat=3),(F(x,sum(bw)) for x in bw)))
        # Same hyperedge law in different roles for the two seed blocks.
        for roles in [(0,1),(0,2),(1,2)]:
            q=marginal(P,roles)
            Q=c4couple(q)
            mu=[F(r.randrange(1,11),12) for _ in range(2)]
            mus=[[(1-x),x] for x in mu]
            B={X:mus[0][X[0]]*mus[1][X[1]] for X in q}
            B4={X:mus[0][X[0]]*mus[0][X[1]]*mus[1][X[2]]*mus[1][X[3]] for X in Q}
            assert dkl(Q,B4)<=4*dkl(q,B)+D("1e-55")
            ncheck+=1
    # One full all-edge KL lift and nonuniform conditioning across the two C4 blocks.
    bw=[2,1,0,5,7,4,3,1]
    P=dict(zip(product(range(2),repeat=3),(F(x,sum(bw)) for x in bw)))
    def lift_cycle(S,core,priv):
        Q=c4couple(marginal(P,S))
        V=list(core)
        for e,j in zip(C4,priv):
            i0,i1=e[0],2+e[1]
            T=marginal(P,S)
            # Ensure private coordinate role is simply the missing element of {0,1,2}.
            dim=(set(range(3))-set(S)).pop()
            R={}
            for X,q in Q.items():
                if not q:continue
                for b in range(2):
                    Y=[0]*3
                    Y[S[0]],Y[S[1]],Y[dim]=X[i0],X[i1],b
                    if P[tuple(Y)]:R[X+(b,)]=q*P[tuple(Y)]/T[X[i0],X[i1]]
            Q=R;V.append(j)
        return V,Q
    V1,Q1=lift_cycle((0,1),[0,1,2,3],[4,5,6,7])
    V2,Q2=lift_cycle((0,2),[0,8,4,9],[2,10,11,12])
    shared=(0,2,4)
    I1=[V1.index(i) for i in shared];I2=[V2.index(i) for i in shared]
    indexed=defaultdict(list)
    for Y,q in Q2.items():
        a=tuple(Y[i] for i in I2)
        indexed[a].append((Y,q/P[a]))
    Q=defaultdict(F)
    for X,p in Q1.items():
        a=tuple(X[i] for i in I1)
        for Y,q in indexed[a]:
            Z=dict(zip(V2,Y));Z.update(zip(V1,X))
            edge_basis=(Z[11],Z[4]);den=marginal(P,(1,2))[edge_basis]
            for b in range(2):
                pp=P[b,*edge_basis]
                if pp:Q[tuple(Z[i] for i in range(13))+(b,)]+=p*q*pp/den
    assert sum(Q.values())==1
    assert all(marginal(Q,e)=={k:z for k,z in P.items() if z} for e in HP)
    cutbase={X:F(1,8) for X in P}
    Qbase={X:F(1,2**HP_N) for X in Q}
    AB=marginal(P,(1,2));ABbase={X:F(1,4) for X in AB}
    assert dkl(Q,Qbase)<=8*dkl(P,cutbase)-dkl(AB,ABbase)+D('1e-55')

def hom_graph(H,n,adj):
    E=shadow(H);V=max(max(e) for e in H)+1
    mask=[sum(1<<y for y in range(n) if tuple(sorted((x,y))) in adj) for x in range(n)]
    nbr=[{i for i in range(V) if tuple(sorted((i,j))) in E} for j in range(V)]
    order=[];rem=set(range(V))
    while rem:
        j=max(rem,key=lambda x:(len(nbr[x]&set(order)),len(nbr[x]),-x))
        order.append(j);rem.remove(j)
    keep=[tuple(nbr[j]&set(order[:i])) for i,j in enumerate(order)]
    vals=[0]*V
    def count(i):
        if i==V:return 1
        j=order[i]; options=(1<<n)-1
        for k in keep[i]:options&=mask[vals[k]]
        h=0
        while options:
            z=options&-options;options^=z;vals[j]=z.bit_length()-1
            h+=count(i+1)
        return h
    return count(0)
q=3
tri={((x%q),q+(x+d)%q,2*q+(x+2*d)%q) for x,d in product(range(q),(0,1))}
G=shadow(tri)
assert {tuple(T) for T in combinations(range(3*q),3) if all(e in G for e in combinations(T,2))}==tri
assert all(sum(set(e)<=set(T) for T in tri)==1 for e in G)
hh=hom_graph(HP,3*q,G)
assert 0<hh<=9**6
assert (1,2,4) not in HM and all(e in shadow(HM) for e in combinations((1,2,4),2))
miss_hom=hom_graph(HM,3*q,G)
assert 0<miss_hom<=9**3

# Symmetric 2-step 3-graphon for the invalid uncovered join: high 5/8 and low 1/8.
coef=[0]*6
for X in product((0,1),repeat=9):
    A=[1]
    for i,j,k in HM:
        s=3 if X[i]==X[j]==X[k] else -1
        A=[x-s*y for x,y in zip(A+[0],[0]+A)]
    for i,x in enumerate(A):coef[i]+=x
poly=[F(z,512) for z in coef]
assert poly==[1,0,0,-1,2,0]
assert sum(x*F(1,4)**i for i,x in enumerate(poly))==F(127,128)
print("C4 exact edge-marginal lifts:",ncheck)
print("two different core roles / 8 edges / 14 vertices; antisparse host hom count:",hh)
print("uncovered join ratio t(H)/p^5 = 127/128; finite sparse host hom count:",miss_hom)
print("uncovered join polynomial:",poly)
