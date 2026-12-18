#!/usr/bin/env python3
"""#390 exact boxes, root cut, hyperplane sweep, and correlated counterexamples."""
from itertools import product
from fractions import Fraction as F
from math import prod, lcm
from random import Random
from functools import cmp_to_key

def bits(z,n):return tuple(i for i in range(n) if z>>i&1)

def downsets(n,edge):
    prev=[sum(1<<i for i,j in edge if j==x) for x in range(n)]
    def rec(X,k):
        yield X
        for x in range(k,n):
            if X&prev[x]==prev[x]:
                yield from rec(X|(1<<x),x+1)
    return rec(0,0)

def graph_product(factors):
    V=list(product(*(range(len(w)) for w,e in factors)))
    ix={v:i for i,v in enumerate(V)}
    mass=[prod(factors[i][0][z] for i,z in enumerate(v)) for v in V]
    edges={}
    for j,v in enumerate(V):
        for i,(w,e) in enumerate(factors):
            off=prod(factors[h][0][z] for h,z in enumerate(v) if h!=i)
            for l,z,c in e:
                if v[i]==l:
                    v2=tuple(z if h==i else v[h] for h in range(len(v)))
                    edges[j,ix[v2]]=off*c
    return V,mass,edges

def wc(mass,edges,D):
    W=sum(mass[x] for x in bits(D,len(mass)))
    B=sum(c for (x,y),c in edges.items() if ((D>>x)^(D>>y))&1)
    return F(W),F(B)

def factor(f,method):
    w,e=f; n=len(w); ec={(i,j):cap for i,j,cap in e}
    sets=range(1,1<<n) if method=="graph" else [D for D in downsets(n,ec) if D]
    return {D:wc(w,ec,D) for D in sets}

def logsign(terms):
    terms=[(F(c),F(x)) for c,x in terms if c and x!=1]
    d=lcm(*(c.denominator for c,x in terms))
    y=prod(x**int(c*d) for c,x in terms)
    return (y>1)-(y<1)

# theta is log(r) times nonnegative rational u; 0 is (0,1).
def theta_cmp(t,u):return logsign([(t[0],t[1]),(-u[0],u[1])])

def sweep(fopts):
    corners=[(F(0),F(1))]
    for O in fopts:
        z=list(O.values())
        for j,(v,b) in enumerate(z):
            for p,q in z[j+1:]:
                r=v/p; dy=q/p-b/v
                if dy and ((r>1 and dy>0) or (r<1 and dy<0)):
                    inv=1/dy
                    corners.append((inv,r) if inv>0 else (-inv,1/r))
    corners.sort(key=cmp_to_key(theta_cmp))
    out=set()
    for j,T in enumerate(corners):
        if j and theta_cmp(T,corners[j-1])==0: continue
        K=[]
        for O in fopts:
            def compare(i,j):
                v,b=O[i]; p,q=O[j]
                d=b/v-q/p
                sign=logsign([(1,v/p),(d*T[0],T[1])])
                if sign==0 and d:sign=(d>0)-(d<0) # right-hand linear-envelope state
                return sign
            K.append(min(O,key=cmp_to_key(compare)))
        out.add(tuple(K))
    return out

def Fproduct(opts,masks):
    v=prod(D[A][0] for D,A in zip(opts,masks))
    t=sum(D[A][1]/D[A][0] for D,A in zip(opts,masks))
    return v,v*t

r=Random(390)
ntests=pen=sw=0
def audit(shape,method,rounds):
    global ntests,pen,sw
    for rr in range(rounds):
        Fs=[([F(r.randrange(1,7)) for _ in range(n)],
             [(i,j,F(r.randrange(1,6))) for i,j in es]) for n,es in shape]
        V,W,E=graph_product(Fs)
        N=len(V); total=sum(W); full=(1<<N)-1
        ideals=range(1,1<<N) if method=="graph" else [D for D in downsets(N,E) if D]
        Opts=[factor(f,method) for f in Fs]
        candidates=sweep(Opts)
        assert candidates
        trivial=tuple((1<<n)-1 for n,_ in shape)
        assert trivial in candidates # as theta -> infinity, only zero-boundary full factors
        bestSweep=min(B/(total-M) for D in candidates if D!=trivial for M,B in [Fproduct(Opts,D)])
        bestMin,hits=None,[]
        vals={}
        for D in ideals:
            vol,cost=wc(W,E,D)
            box=tuple(sum(1<<x for x in {V[i][j] for i in bits(D,N)}) for j in range(len(shape)))
            assert vol>0
            isbox=prod(z.bit_count() for z in box)==D.bit_count()
            if isbox:assert (vol,cost)==Fproduct(Opts,box)
            if D!=full:
                h=cost/(total-vol)
                if bestMin is None or h<bestMin:bestMin,hits=h,[isbox]
                elif h==bestMin:hits.append(isbox)
            vals[D]=(vol,cost,isbox)
            ntests+=1
        assert bestMin==bestSweep and all(hits)
        for lam in (F(1,3),F(1),F(8,3),bestMin):
            ans=min(lam*M+B for M,B,ok in vals.values())
            assert all(ok for M,B,ok in vals.values() if lam*M+B==ans)
            swe=min(lam*M+B for D in candidates for M,B in [Fproduct(Opts,D)])
            assert swe==ans
            pen+=1
        sw+=len(candidates)

C2=(2,[(0,1)])
C3=(3,[(0,1),(1,2)])
fork=(3,[(0,1),(0,2)])
diamond=(4,[(0,1),(0,2),(1,3),(2,3)])
triangle=(3,[(0,1),(1,2),(0,2)])
quadcycle=(4,[(0,1),(1,2),(2,3),(0,3)])
for shape,k in [([C3,C2],10),([C3,C3],7),([diamond,fork],6),([fork,C2,C2],8),([C2,C2,C2,C2],4)]:
    audit(shape,"poset",k)
for shape,k in [([triangle,C2],10),([C3,triangle],6),([C2,quadcycle],6),([C2,C2,C2],8)]:
    audit(shape,"graph",k)

def controls():
    def winners(factors,actual,capchange=None):
        V,W,E=graph_product(factors)
        N=len(V)
        if capchange is not None:E=capchange(V)
        W=actual
        M=sum(W)
        q={}
        for D in downsets(N,E):
            if D in(0,(1<<N)-1):continue
            u,b=wc(W,E,D)
            R=tuple(V[i] for i in range(N) if not D>>i&1)
            box=prod(len({V[i][j] for i in bits(D,N)}) for j in range(len(factors)))==D.bit_count()
            q[R]=(b/(M-u),box)
        best=min(z for z,b in q.values())
        best_box=min(z for z,b in q.values() if b)
        assert [R for R,(z,b) in q.items() if z==best]==[(tuple(n-1 for w,e in factors for n in [len(w)]),)]
        return best,best_box
    A=([2,2,1],[(0,1,2),(1,2,2)])
    B=([1,1],[(0,1,1)])
    assert winners([A,B],[1,1,1,1,1,20])==(F(3,20),F(1,6))
    C=([1,1],[(0,1,1)])
    def natural(V):
        w=[5,1,1,10]
        return {(i,j):w[i] for i,x in enumerate(V) for j,y in enumerate(V)
                if sum(b-a for a,b in zip(x,y))==1 and all(a<=b for a,b in zip(x,y))}
    assert winners([C,C],[5,1,1,10],natural)==(F(1,5),F(6,11))
    def edges_only(V):
        return {e:(5 if e[0]==0 else 1) for e in [(0,1),(0,2),(1,3),(2,3)]}
    assert winners([C,C],[1,1,1,1],edges_only)==(F(2),F(3))
controls()
print("exact admissible sets verified:",ntests)
print("penalized optima / sweep states:",pen,sw)
print("three correlation controls: 3/20 < 1/6; 1/5 < 6/11; 2 < 3")
