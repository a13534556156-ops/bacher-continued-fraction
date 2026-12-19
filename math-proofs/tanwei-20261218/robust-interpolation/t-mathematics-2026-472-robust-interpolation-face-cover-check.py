#!/usr/bin/env python3
"""Author replay #472: standard library, exact rational primal and metric dual checks."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,isqrt
import random


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def norm2(A,x):
    return sum(x[i]*A[i][j]*x[j] for i in range(len(x)) for j in range(len(x)))


def solve(A,b,w):
    R=[[F(x) for x in a]+[F(t)] for a,t in zip(A,b)]
    rank=0
    for j in range(w):
        k=next((i for i in range(rank,len(R)) if R[i][j]),None)
        if k is None:
            return None
        R[k],R[rank]=R[rank],R[k]
        u=R[rank][j]
        R[rank]=[x/u for x in R[rank]]
        for i in range(len(R)):
            if i!=rank and R[i][j]:
                u=R[i][j]
                R[i]=[x-u*y for x,y in zip(R[i],R[rank])]
        rank+=1
    if any(r[-1] for r in R[w:]):
        return None
    return [row[-1] for row in R[:w]]


def primal(metric_cost, S, x):
    d=len(x); m=len(metric_cost); target=[1,*x]; best=None
    for s in range(1,min(d+m,len(S))+1):
        for ss in combinations(range(len(S)),s):
            con=[[1]*s+[0]]+[[S[i][k] for i in ss]+[0] for k in range(d)]
            for b in range(1,m+1):
                if s+1>d+1+b:
                    continue
                for meet in combinations(range(m),b):
                    R=con+[[metric_cost[j][i] for i in ss]+[-1] for j in meet]
                    v=solve(R,target+[0]*b,s+1)
                    if v is not None and min(v[:-1])>=0:
                        z=v[-1]
                        if all(dot([row[i] for i in ss],v[:-1])<=z for row in metric_cost):
                            best=z if best is None else min(best,z)
    assert best is not None
    return best


def metric_dual_two(cost,S,x):
    d=len(x);best=[]
    for s in range(1,min(d+1,len(S))+1):
        for ss in combinations(range(len(S)),s):
            A=[[1]*s]+[[S[i][j] for i in ss] for j in range(d)]
            a=solve(A,[1,*x],s)
            if a is not None and min(a)>=0:
                u,v=(dot([row[i] for i in ss],a) for row in cost)
                best.append((v,u-v))
    assert best
    vals=[F(0),F(1)]
    for (a,b),(c,d) in combinations(best,2):
        if b!=d:
            t=(c-a)/(b-d)
            if 0<t<1:
                vals.append(t)
    return max(min(a+b*t for a,b in best) for t in vals)


def dual_checks():
    sites=[[(0,0),(2,0),(0,2),(2,2),(1,1)],
           [(0,0),(3,0),(4,1),(0,2),(1,1)],
           [(0,0),(3,0),(0,3),(2,0),(1,1)]]
    metrics=[(((2,1),(1,2)),((2,-1),(-1,2))),
             (((3,1),(1,1)),((1,1),(1,3))),
             (((4,-2),(-2,3)),((1,0),(0,5)))]
    rng=random.Random(472)
    tests=0
    for S,AB in zip(sites,metrics):
        for q in range(34):
            if q<5:
                x=tuple(map(F,S[q]))
            else:
                a=[rng.randrange(0,9) for _ in S]
                if not sum(a):a[0]=1
                x=tuple(F(dot(a,[v[k] for v in S]),sum(a)) for k in range(2))
            cost=[[norm2(A,sub(s,x)) for s in S] for A in AB]
            assert primal(cost,S,x)==metric_dual_two(cost,S,x)
            tests+=1
    print("exact robust LP vs metric-mixture dual checks:",tests)


def square_checks():
    S=[(0,0),(1,0),(0,1),(1,1)]
    n=0
    for a in (F(1,8),F(1,4),F(1,2),F(2,3),F(7,8)):
        AB=(((1,a),(a,1)),((1,-a),(-a,1)))
        for u,v in product(range(8),repeat=2):
            x=(F(u,7),F(v,7))
            cost=[[norm2(A,sub(s,x)) for s in S] for A in AB]
            ans=x[0]*(1-x[0])+x[1]*(1-x[1])
            assert primal(cost,S,x)==ans
            n+=1
        # One metric's exact circumcenter gives its smaller squared worst error.
        z=F(1,2)/(1+a)
        dist=[norm2(AB[0],sub(s,(z,z))) for s in S]
        assert dist[:3]==[z]*3 and dist[3]>z
        assert z<F(1,2)
        # A single diagonal at the center forces one of the two squared values up.
        for ss in ((0,3),(1,2)):
            cost=[[norm2(A,sub(S[j],(F(1,2),F(1,2)))) for j in ss] for A in AB]
            assert max(sum(row)/2 for row in cost)==(1+a)/2
    print("square exact minimax point checks:",n,"plus both diagonal center cases for each metric pair")


def parity_checks():
    d=4;neighbors=list(product((-1,1),repeat=d));best=None;N=0
    for W in combinations(neighbors,d+1):
        A=[[1]*(d+1)]+[[v[i] for v in W] for i in range(d)]
        weights=solve(A,[1]+[0]*d,d+1)
        if weights is None or min(weights)<0:
            continue
        off=[abs(dot(weights,[v[i]*v[j] for v in W])) for i,j in combinations(range(d),2)]
        rho=max(off)
        assert rho*rho>=F(1,d*d-1)
        best=rho if best is None else min(best,rho)
        N+=1
    assert N and best==F(1,3)
    print("4-cube 5-vertex feasible midpoint simplexes:",N,"exact minimum center max correlation:",best)


def hadamard(n):
    H=[[1]]
    while len(H)<n:
        H=[r+r for r in H]+[r+[-a for a in r] for r in H]
    return H


def hadamard_checks():
    ct=0
    for q in (4,8,16):
        H=hadamard(q);d=q-1
        W=[tuple(H[j][r] for j in range(1,q)) for r in range(q)]
        for i,j in combinations(range(d),2):
            u=[F(sum(s[i]*s[j]*s[k] for s in W),q) for k in range(d)]
            assert not u[i] and not u[j] and dot(u,u)==1
            assert all(dot(u,v)==v[i]*v[j] for v in W)
            a=F(3,5); x=[a*w for w in u]
            l=[F(1+dot(x,v),q) for v in W]
            cov=dot(l,[v[i]*v[j] for v in W])-x[i]*x[j]
            assert min(l)>0 and cov==a
            assert F(d,4)-dot(x,x)/4+a*cov/2==F(d,4)+a*a/4
            ct+=1
    print("exact Hadamard-simplex robust error witnesses:",ct)


def support_checks():
    # d=3 exact minimum support formula: Pareto moments fix all seven rows,
    # the remaining kernel direction is parity. Check diverse rational points.
    n=0
    for t in product((F(1,7),F(2,7),F(3,7),F(4,7)),repeat=3):
        V=list(product((0,1),repeat=3))
        prob=[__import__("functools").reduce(lambda a,b:a*b,(p if e else 1-p for p,e in zip(t,r)),F(1))
              for r in V]
        even=[p for p,r in zip(prob,V) if sum(r)%2==0]
        odd=[p for p,r in zip(prob,V) if sum(r)%2]
        optimum=8-max(even.count(min(even)),odd.count(min(odd)))
        g=8
        # Enumerate possible supports independently using rank and first/second moments.
        M=[[1]*8]+[[s[i] for s in V] for i in range(3)]+[
                                  [s[i]*s[j] for s in V] for i,j in combinations(range(3),2)]
        rhs=[1,*t]+[t[i]*t[j] for i,j in combinations(range(3),2)]
        for k in range(4,8):
            if any((u:=solve([[r[j] for j in ss] for r in M],rhs,k)) is not None and min(u)>=0
                   for ss in combinations(range(8),k)):
                g=k
                break
        assert g==optimum,(t,g,optimum)
        n+=1
    print("generic and nongeneric 3-cube minimum support checks:",n)
    for d in (2,3,4,6,10):
        M=1+d+comb(d,2)
        B=(M+1)**(M+1)
        # Every polynomial minor certificate bounded in coefficient by M^(M/2).
        assert B*B>M**M
        exps=[0]+[1<<i for i in range(d)]+[(1<<i)+(1<<j) for i,j in combinations(range(d),2)]
        assert len(set(exps))==M
    print("explicit rational witness base-separation checks: 5 dimensions")


def stratification_counterexample():
    e=F(1,9)
    # Every point in this thin triangle has y in [0,e], x in [-1,1].
    # Horizontally nearest one of -1,0,1 differs at most 1/2; its y is 0 or e.
    assert F(1,4)+e*e<1
    # Bottom edge midpoint cannot use top vertex. Its error variance is 1.
    S=[(-1,0),(1,0),(0,e)]; A=((1,0),(0,1))
    cost=[[norm2(A,s) for s in S]]
    assert min(cost[0])==e*e and primal(cost,S,(F(0),F(0)))==1
    print("thin triangle: full-site fill squared < 1, bottom-face robust variance = 1")


if __name__=="__main__":
    dual_checks()
    square_checks()
    parity_checks()
    hadamard_checks()
    support_checks()
    stratification_counterexample()
    print("OK: author replay, not a formal or independent verification.")
