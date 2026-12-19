"""Tanwei #412 replay: stdlib geometry, integer traces, exact path collisions."""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

def add(A,x,y):
    A[x].add(y);A[y].add(x)

def asymp_arithmetic():
    for k in range(2,51):
        L=2*k+1
        e=F(2*L-3,L*(L-2))
        # d/r regimes cross at r=V^{-1/(4k^2-1)}, or r/N=V^{(L-1)/(L(L-2))}.
        assert F(1,k)-F(k-1,k*(4*k*k-1))==e
        assert F(2*k-1,2*k*k-1)+F(2*k*(k-1),(2*k*k-1)*(4*k*k-1))==e
        assert F(1,L)+F(L-1,L*(L-2))==e
        assert 1-F((L-3)*(L-1),L*(L-2))==e
    print("49 exact exponent checks in both incidence regimes")

def normalize(u,q):
    t=next(x for x in u if x)*1
    z=pow(t,-1,q)
    return tuple((x*z)%q for x in u)

def hexagon(q):
    def Q(x):
        return (x[0]*x[4]+x[1]*x[5]+x[2]*x[6]-x[3]**2)%q
    P=[]
    for j in range(7):
        for tail in product(range(q),repeat=6-j):
            x=(0,)*j+(1,)+tail
            if not Q(x):P.append(x)
    idx={x:i for i,x in enumerate(P)}
    N=len(P)
    assert N==(q+1)*(q**4+q**2+1)
    lines=set()
    eq=[(0,1,3,6),(1,2,3,4),(2,0,3,5),(0,3,5,6),(1,3,6,4),(2,3,4,5)]
    for x,y in combinations(P,2):
        if Q(tuple(a+b for a,b in zip(x,y))):continue
        if any((x[i]*y[j]-x[j]*y[i]-x[k]*y[l]+x[l]*y[k])%q
               for i,j,k,l in eq):continue
        row=[idx[y]]
        for t in range(q):
            row.append(idx[normalize(tuple((a+t*b)%q for a,b in zip(x,y)),q)])
        assert len(set(row))==q+1
        lines.add(tuple(sorted(row)))
    assert len(lines)==N
    return N,sorted(lines)

def bipartite(n,lines):
    A=[set() for _ in range(n+len(lines))]
    for j,E in enumerate(lines,n):
        for i in E:
            add(A,i,j)
    return A

def girth(A):
    shortest=len(A)+1
    for s in range(len(A)):
        d={s:0}; prev={s:-1}; Q=deque([s])
        while Q:
            u=Q.popleft()
            for v in A[u]:
                if v not in d:
                    d[v]=d[u]+1
                    prev[v]=u
                    Q.append(v)
                elif prev[u]!=v:
                    shortest=min(shortest,d[v]+d[u]+1)
    return shortest

def shadow(n,lines):
    A=[set() for _ in range(n)]
    for E in lines:
        for x,y in combinations(E,2):
            assert y not in A[x]
            add(A,x,y)
    return A

def trace(A,exps):
    ans=Counter()
    for x in range(len(A)):
        v={x:1}
        for t in range(1,max(exps)+1):
            w=Counter()
            for y,a in v.items():
                for z in A[y]:w[z]+=a
            v=w
            if t in exps:ans[t]+=v[x]
    return ans

def count_falling(r,L):
    return prod(range(r-L+1,r+1)) if r>=L else 0

def hex_examples():
    for q in (2,3):
        n,rows=hexagon(q)
        A=bipartite(n,rows)
        assert {len(a) for a in A}=={q+1} and girth(A)==12
        G=shadow(n,rows)
        d=q*(q+1)
        C3=n*count_falling(q+1,3)
        C5=n*count_falling(q+1,5)+5*(d-1)*C3
        assert trace(G,(3,5))=={3:C3,5:C5}
        print("Cayley hexagon",q,n,"traces",C3,C5)

def cycles(A,n):
    out=[]
    def go(s,p):
        if len(p)==n:
            if s in A[p[-1]] and p[1]<p[-1]:
                out.append(tuple(p))
            return
        for v in A[p[-1]]:
            if v>s and v not in p:
                go(s,p+[v])
    for s in A:
        go(s,[s])
    return out

def girth_fixture(L,short,long,attach):
    # Bipartition indexed inside vertices: labels with side 0 are lines.
    A={0:set()}; side={0:0}
    for n,b in ((2*L-2,short),(2*L,long)):
        for j in range(b):
            off=len(A)
            cs=[0]+list(range(off,off+n-1))
            for h,v in enumerate(cs[1:],1):
                A[v]=set();side[v]=h&1
            for i in range(n):add(A,cs[i],cs[(i+1)%n])
    for v in list(A):
        for i in range((v+attach)%3):
            w=len(A)
            A[w]=set();side[w]=1-side[v];add(A,v,w)
    return A,side

def paths_kernel(A,side,L):
    out=Counter()
    for s in A:
        if side[s]:continue
        z={(s,-1):1}
        for j in range(L):
            n=Counter()
            for (u,v),a in z.items():
                for w in A[u]:
                    if w!=v:n[w,u]+=a
            z=n
        for (u,_),a in z.items():out[s,u]+=a
    return out

def collision_checks():
    cases=0
    for L in (5,7,9):
        for s,t in ((1,0),(0,1),(1,1),(2,1),(1,2)):
            for a in range(2):
                A,side=girth_fixture(L,s,t,a)
                assert girth(A)>=2*L-2
                S=cycles(A,2*L-2)
                T=cycles(A,2*L)
                assert (len(S),len(T))==(s,t)
                defect=sum(sum(len(A[v])-2 for v in C) for C in S)
                P=paths_kernel(A,side,L)
                assert sum(x*(x-1)//2 for x in P.values())==L*len(T)+defect
                cases+=1
    print(cases,"exact path-pair collision checks (including positive short-circuit defect)")

if __name__=="__main__":
    asymp_arithmetic()
    collision_checks()
    hex_examples()
