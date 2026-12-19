#!/usr/bin/env python3
"""#402 exact author replay: all numbers are rational, no solver dependency."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

def path(n): return [(j,j+1) for j in range(n)]
def ed(a,b): return (min(a,b),max(a,b))
def nverts(E): return 1+max(max(e) for e in E)

def maps(S,T):
    s=nverts(S); t=nverts(T)
    E=set(S); A=[set() for _ in range(s)]
    for a,b in S: A[a].add(b); A[b].add(a)
    G=[set() for _ in range(t)]
    for a,b in T: G[a].add(b); G[b].add(a)
    p=[]
    def step():
        i=len(p)
        if i==t: yield tuple(p); return
        cand=set(range(s))
        for v in G[i]:
            if v<i: cand &= A[p[v]]
        for j in sorted(cand):
            p.append(j); yield from step(); p.pop()
    yield from step()

def cost(S,T,h,a,c):
    W=dict(zip(S,c))
    return sum(a[x] for x in h)+sum(W[ed(h[u],h[v])] for u,v in T)

def check(S,T,a,c,den,answer,dual):
    w=list(maps(S,T)); z=list(maps(S,S))
    assert sum(a)+sum(c)==den
    assert min(cost(S,T,h,a,c) for h in w)==den*answer
    assert min(cost(S,S,h,a,c) for h in z)==den
    assert sum(p for _,p in dual)==1
    vertex=Counter(); edge=Counter()
    for h,p in dual:
        assert h in w and p>=0
        for u in h: vertex[u]+=p
        for x,y in T: edge[ed(h[x],h[y])]+=p
    assert max((*vertex.values(),*edge.values()))==answer
    return len(w),len(z),vertex,edge

def word_graph(S,a,c,N,M):
    A=[]; groups=[]
    for ava in a:
        groups.append(list(range(len(A),len(A)+N**(M-ava))))
        A.extend(set() for _ in groups[-1])
    for (u,v),k in zip(S,c):
        for i,x in enumerate(groups[u]):
            for j,y in enumerate(groups[v]):
                if i//N**(M-a[u]-k)==j//N**(M-a[v]-k):
                    A[x].add(y); A[y].add(x)
    return A

def walks(A,n):
    f=[1]*len(A)
    for _ in range(n): f=[sum(f[y] for y in row) for row in A]
    return sum(f)

def main():
    S=path(5); T=path(3)
    a=[0,2,2,2,2,0]; c=[1,0,0,0,1]
    dual=[((0,1,0,1),F(1,10)),((0,1,2,1),F(1,10)),((0,1,2,3),F(3,10)),
          ((2,3,4,5),F(3,10)),((4,3,4,5),F(1,10)),((4,5,4,5),F(1,10))]
    n3,n5,v,e=check(S,T,a,c,10,F(7,10),dual)
    assert [10*v[i] for i in range(6)]==[6,7,7,7,7,6]
    assert [10*e[x] for x in S]==[7,5,6,5,7]
    print('P5 to P3:',F(7,10),'map counts:',n3,n5)
    for N in (2,3,4):
        G=word_graph(S,a,c,N,3)
        assert len(G)==2*N**3+4*N
        H=[]
        for m in (3,5):
            hom=sum(N**(3*(m+1)-cost(S,path(m),h,a,c)) for h in maps(S,path(m)))
            assert hom==walks(G,m)
            H.append(hom)
        assert H[0]**10*len(G)**2>H[1]**7
        print('word graph N,n,hom3,hom5:',N,len(G),*H)
    # Blekherman-Raymond upper as a short independent combination.
    y=[0]*8
    y[3]+=10;y[7]-=5
    y[0]+=2;y[5]-=7;y[7]+=5
    assert y==[2,0,0,10,0,-7,0,0]
    S=[(0,1),(0,2),(0,3),(3,4),(3,5),(3,6)]
    T=[(0,1),(0,2),(0,3),(3,4),(4,5)]
    a=[1,0,0,6,0,0,0];c=[2,2,0,0,0,0]
    dual=[((0,1,1,1,0,1),F(12,55)),((0,2,2,2,0,2),F(8,55)),
          ((3,4,4,6,3,4),F(4,11)),((3,5,5,0,2,0),F(2,11)),((3,5,5,6,3,5),F(1,11))]
    X=check(S,T,a,c,11,F(12,11),dual)
    print('branched D to fork:',F(12,11),'map counts:',*X[:2])

if __name__=='__main__': main()
