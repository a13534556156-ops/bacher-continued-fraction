#!/usr/bin/env python3
"""#479: exact rational common-rank repair and signed-edge benchmark."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def vecsum(xs,w):
    return tuple(sum(a*z for a,z in zip(w,rs)) for rs in zip(*xs))


def mean(ls):
    return sum(ls)/len(ls)


def sq(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))


def sample_repair(Z,alpha):
    """Empirical joint array row x source x coordinate, rows equally weighted."""
    n,m,d=len(Z),len(alpha),len(Z[0][0])
    S=[vecsum(x,alpha) for x in Z]
    q=[[[p for p in sorted(z[s][i] for z in Z)] for i in range(d)] for s in range(m)]
    qr=[vecsum([[q[s][i][r] for i in range(d)] for s in range(m)],alpha)
        for r in range(n)]
    order=[sorted(range(n),key=lambda r:S[r][i]) for i in range(d)]
    rank=[[0]*d for _ in Z]
    for i in range(d):
        for k,r in enumerate(order[i]):
            rank[r][i]=k
    T=[tuple(qr[rank[r][i]][i] for i in range(d)) for r in range(n)]
    new=[[[q[s][i][rank[r][i]] for i in range(d)] for s in range(m)] for r in range(n)]
    for r in range(n):
        assert vecsum(new[r],alpha)==T[r]
    for s,i in product(range(m),range(d)):
        assert sorted(U[s][i] for U in new)==q[s][i]
    Ds=[mean([t[i]**2 for t in T])-mean([p[i]**2 for p in S]) for i in range(d)]
    Ws=[mean([(t[i]-s[i])**2 for s,t in zip(S,T)]) for i in range(d)]
    for i in range(d):
        assert 0<=Ws[i]<=Ds[i]
        # Exact lower-tail integral condition for convex order.
        total=F(0)
        for k,j in enumerate(order[i]):
            total+=S[j][i]-qr[k][i]
            assert total>=0
        assert total==0
        # Check each scalar Fenchel estimate and its summed consequence.
        fixed=sum(alpha[s]**2*mean([(old[s][i]-u[s][i])**2 for old,u in zip(Z,new)])
                  for s in range(m))
        for s in range(m):
            L=F(0)
            for r in range(n-1):
                dt=qr[r+1][i]-qr[r][i]
                dy=q[s][i][r+1]-q[s][i][r]
                if dt:
                    L=max(L,dy/dt)
                else:
                    assert dy==0
            U=mean([(p[s][i]-v[s][i])**2 for p,v in zip(Z,new)])
            V=mean([t[i]*(v[s][i]-p[s][i]) for p,v,t in zip(Z,new,T)])
            assert U<=2*L*V and L<=1/alpha[s] and V>=0
        assert fixed<=Ds[i]+Ws[i]<=2*Ds[i]
    return Ds,Ws


def reverse_check(rng):
    n,m,d=rng.randint(3,11),rng.randint(2,5),rng.randint(1,5)
    w=[rng.randrange(1,8) for s in range(m)]
    alpha=[F(x,sum(w)) for x in w]
    # Strict coordinate slope ratios, but layouts need not have a common copula.
    q=[[[F(p) for p in sorted(rng.sample(range(-15,25),n))]
        for i in range(d)] for j in range(m)]
    ranks=[rng.sample(range(n),n) for i in range(d)]
    Y=[[[q[s][i][ranks[i][j]] for i in range(d)] for s in range(m)] for j in range(n)]
    s_perm=[rng.sample(range(n),n) for s in range(m)]
    X=[[Y[s_perm[s][j]][s] for s in range(m)] for j in range(n)]
    S=[vecsum(x,alpha) for x in X]
    T=[vecsum(y,alpha) for y in Y]
    cost=F(0)
    for i in range(d):
        tq=sorted(t[i] for t in T)
        for s in range(m):
            kappa=min((q[s][i][r+1]-q[s][i][r])/(tq[r+1]-tq[r]) for r in range(n-1))
            assert kappa>0
            U=mean([(x[s][i]-y[s][i])**2 for x,y in zip(X,Y)])
            K=mean([t[i]*(y[s][i]-x[s][i]) for x,y,t in zip(X,Y,T)])
            assert 0<=2*K<=U/kappa
            cost+=alpha[s]*U/kappa
    eS=mean([sum(v*v for v in s) for s in S])
    eT=mean([sum(v*v for v in t) for t in T])
    assert 0<=eT-eS<=cost
    return d


def graph_case(n,edges,alpha):
    d=len(edges)
    vs=[[F(0)]*d for _ in range(n)]
    G0=F(0)
    for j,(u,v,s,t,sgn) in enumerate(edges):
        vs[u][j]=s
        vs[v][j]=sgn*t
        G0+=alpha[u]*(1-alpha[u]-alpha[v])*s*s
        G0+=alpha[v]*(1-alpha[u]-alpha[v])*t*t
        G0+=alpha[u]*alpha[v]*(s-t)**2
    optimum,repair=F('1e100'),F('1e100')
    for sign in product((-1,1),repeat=n):
        samples=[[sgn*v for v in vec] for sgn,vec in zip(sign,vs)]
        y=vecsum(samples,alpha)
        cost=sum(a*sq(x,y) for a,x in zip(alpha,samples))
        bad=[(u,v,s,t) for u,v,s,t,sgn in edges if sign[u]*sign[v]!=sgn]
        bar=sum(4*alpha[u]*alpha[v]*s*t for u,v,s,t in bad)
        rp=sum(4*min((alpha[u]*s)**2,(alpha[v]*t)**2) for u,v,s,t in bad)
        assert cost==G0+bar
        # Independent minimization over edge labels, each local bit can be
        # optimized without enumerating unrelated edges.
        manual=F(0)
        for j,(u,v,s,t,sgn) in enumerate(edges):
            manual+=min(alpha[u]**2*(sign[u]*s-y*s)**2+
                        alpha[v]**2*(sign[v]*sgn*t-y*t)**2 for y in (-1,1))
        assert manual==rp
        optimum=min(optimum,bar)
        repair=min(repair,rp)
    assert 0<=repair<=optimum
    return G0,optimum,repair


def main():
    rng=Random(479)
    cols=0
    strict=0
    for idx in range(72):
        n,m,d=rng.randint(3,13),rng.randint(2,6),rng.randint(1,5)
        w=[rng.randrange(1,10) for s in range(m)]
        alpha=[F(j,sum(w)) for j in w]
        # Include repeated atoms and coordinate ties.
        Z=[[[F(rng.randrange(-3,4)) for i in range(d)] for s in range(m)] for r in range(n)]
        Ds,Ws=sample_repair(Z,alpha)
        cols+=d
        strict+=sum(d>w for d,w in zip(Ds,Ws))
    rc=sum(reverse_check(rng) for _ in range(38))
    a=[F(1,3)]*3
    triangle=[(0,1,F(1),F(1),1),(1,2,F(1),F(1),1),(0,2,F(1),F(1),-1)]
    assert graph_case(3,triangle,a)==(F(2,3),F(4,9),F(4,9))
    for j in range(2,14):
        t=F(1,j)
        e=[(0,1,t,F(1),1),*triangle[1:]]
        assert graph_case(3,e,a)[1:] == (F(4,9)*t,F(4,9)*t*t)
        e=[(0,1,t,t,1),*triangle[1:]]
        assert graph_case(3,e,a)[1:] == (F(4,9)*t*t,F(4,9)*t*t)
    for i in range(24):
        n=rng.randrange(2,7)
        w=[rng.randrange(1,9) for s in range(n)]
        alpha=[F(z,sum(w)) for z in w]
        E=[(u,v,F(rng.randint(1,5),rng.randint(1,5)),
              F(rng.randint(1,5),rng.randint(1,5)),rng.choice((-1,1)))
           for u,v in combinations(range(n),2) if rng.random()<.6]
        if E:
            graph_case(n,E,alpha)
    print('exact coordinate repairs:',cols,'; strict square-distance control:',strict,
          '; reverse slope controls:',rc)
    print('triangle lower 2/3, true 10/9, compatibility squared repair 4/9')
    print('unequal weak edge: gap (4/9)t, compatibility squared repair (4/9)t^2')
    print('author replay: PASS')


if __name__=='__main__':
    main()
