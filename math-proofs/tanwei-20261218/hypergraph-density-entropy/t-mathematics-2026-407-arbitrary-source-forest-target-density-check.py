#!/usr/bin/env python3
"""#407 exact replay of the forest-target exponent and prefix rank examples."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product

def ed(a,b): return tuple(sorted((a,b)))

def forest(n,es):
    p=list(range(n))
    def root(a):
        while p[a]!=a:a=p[a]
        return a
    k=0
    for a,b in es:
        x,y=root(a),root(b)
        if x!=y:p[x]=y;k+=1
    return k

def msf(n,E,c):
    Z=[];val=0
    for e in sorted(E,key=lambda e:-c[e]):
        if forest(n,Z+[e])==len(Z)+1:
            Z.append(e);val+=c[e]
    return val

def maps(E,T):
    n=1+max(max(e) for e in E);m=1+max(max(t) for t in T)
    E=set(E)
    return [h for h in product(range(n),repeat=m) if all(ed(h[u],h[v]) in E for u,v in T)]

def cost(T,h,a,b):
    return sum(a[v] for v in h)+sum(b[ed(h[u],h[v])] for u,v in T)

def ccert(E,T,a,b,R,lam,eta):
    n=len(a); H=maps(E,T)
    assert (sum(a)+msf(n,E,b))*R==min(cost(T,h,a,b) for h in H)
    assert sum(w for _,w in lam)==sum(w for _,w in eta)==1
    V,Y,Z=Counter(),Counter(),Counter()
    for h,w in lam:
        assert h in H and w>=0
        for v in h:V[v]+=w
        for u,v in T:Y[ed(h[u],h[v])]+=w
    assert all(V[i]<=R for i in range(n))
    for G,w in eta:
        assert set(G)<=set(E) and forest(n,G)==len(G) and w>=0
        for e in G:Z[e]+=w
    assert all(Y[e]<=R*Z[e] for e in E)
    return len(H)

def prefix_graph(E,a,b,M,N):
    groups=[list(product(range(N),repeat=M-a[v])) for v in range(len(a))]
    off=[sum(map(len,groups[:i])) for i in range(len(a))]
    A=[set() for _ in range(sum(map(len,groups)))]
    for u,v in E:
        h=b[u,v]
        for i,x in enumerate(groups[u]):
            for j,y in enumerate(groups[v]):
                if x[:h]==y[:h]:
                    U,V=off[u]+i,off[v]+j;A[U].add(V);A[V].add(U)
    return A,groups

def hom_treepath(A,k):
    w=[1]*len(A)
    for _ in range(k):w=[sum(w[j]for j in s)for s in A]
    return sum(w)

def sun_twoleaves(A):
    return sum(len(L)**2*sum(len(A[j]&L) for j in L) for L in A)

def main():
    E=((0,1),(0,2),(1,2));T=((0,1),(1,2),(2,3));a=(0,0,0)
    B={e:1 for e in E}
    Z=maps(E,T)
    assert ccert(E,T,a,B,F(3,2),[(h,F(1,len(Z))) for h in Z],
        [(G,F(1,3))for G in combinations(E,2)])==24
    naive_a=(1,1,1); naive_b={e:0 for e in E}
    assert F(min(cost(T,h,naive_a,naive_b)for h in Z),sum(naive_a))==F(4,3)
    print('cyclic-source anti-control, K3 -> P3:',F(3,2),'vs summing all edges',F(4,3))
    E=((0,1),(0,2),(0,3),(0,4),(2,4))
    T=((0,1),(0,2)); a=(2,0,0,0,0); B={e:int(e==(2,4)) for e in E}
    lam=[((0,1,3),F(2,3)),((2,4,4),F(1,6)),((4,2,2),F(1,6))]
    N=ccert(E,T,a,B,F(2,3),lam,[(((0,1),(0,3),(2,4)),F(1))])
    assert N==26
    print('triangle with two pendants -> P2:',F(2,3),'star maps:',N)
    for q in (2,3,4):
        G,_=prefix_graph(E,a,B,2,q)
        X,Y=sun_twoleaves(G),hom_treepath(G,2)
        assert X==32*q**7+4*q**3*(q+1)**2
        assert Y==16*q**4+2*q**2*(q+1)**2+2*q**2
        print('finite witness q,n,hom(source),hom(P2):',q,len(G),X,Y)
    E=((0,1),(0,3),(1,2),(2,3))
    W=((0,1),(0,2),(1,2),(2,3),(1,3))
    for S in (E,W):
        n=4;a=(0,1,0,1);M=3;q=2
        for c in product(range(3),repeat=len(S)):
            B=dict(zip(S,c));_,G=prefix_graph(S,a,B,M,q)
            brute=sum(all(w[i][:B[i,j]]==w[j][:B[i,j]] for i,j in S)for w in product(*G))
            assert brute==q**(sum(M-x for x in a)-msf(n,S,B))
    print('324 exact cyclic prefix-rank checks')
if __name__=='__main__': main()
