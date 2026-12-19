#!/usr/bin/env python3
"""#399: cut-balance, exact small dual-star witness, and mixed-fold control."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, prod, isqrt

def edges_cycle_square(n):
    return tuple(sorted({tuple(sorted((i,(i+s)%n))) for i in range(n) for s in (1,2)}))
def complete(n):
    return tuple(combinations(range(n),2))
def product_clique_K2(k):
    return tuple(sorted([tuple((a+k*z,b+k*z)) for a,b in combinations(range(k),2) for z in (0,1)]
                       +[(a,a+k) for a in range(k)]))
def neigh(n,E):
    N=[set() for _ in range(n)]
    for x,y in E:N[x].add(y);N[y].add(x)
    return N
def closure(T,N):
    T=set(T)
    while True:
        b={v for v,A in enumerate(N) if len(A&T)>=2}
        if b<=T:return frozenset(T)
        T|=b
def aut(n,E):
    J=set(E)
    return sum(all(tuple(sorted((p[u],p[v]))) in J for u,v in E)
               for p in permutations(range(n)))
def factor_colors(n,E):
    N=neigh(n,E);r=len(N[0]);a=[0]*n
    assert set(map(len,N))=={r}
    off=[(x,y) for x,y in E if x!=0]
    a[0]=(1<<r)-1
    for z,v in enumerate(sorted(N[0])):a[v]=1<<z
    def rec(es):
        if not es:return 1
        def choices(edge):
            u,v=edge
            return ((1<<r)-1)&~(a[u]|a[v])
        e=min(es,key=lambda t:choices(t).bit_count())
        opts=choices(e)
        es=[t for t in es if t!=e]
        u,v=e;b=0
        while opts:
            j=opts&-opts;opts^=j
            a[u]^=j;a[v]^=j;b+=rec(es);a[u]^=j;a[v]^=j
        return b
    return factorial(r)*rec(off)

def rank(Mod,p):
    M=[list(a) for a in Mod];nr=len(M);nc=len(M[0]);s=0
    for j in range(nc):
        u=next((i for i in range(s,nr) if M[i][j]%p),None)
        if u is None:continue
        M[s],M[u]=M[u],M[s];iv=pow(M[s][j]%p,-1,p)
        M[s]=[x*iv%p for x in M[s]]
        for i in range(s+1,nr):
            a=M[i][j]
            M[i]=[(b-a*c)%p for b,c in zip(M[i],M[s])]
        s+=1
    return s
def mat(n,E,folds):
    A=[[0]*len(E) for _ in range(n)]
    for i,(u,v) in enumerate(E):A[u][i]=1;A[v][i]=1 if (u,v) in folds else -1
    return A
def iscut(n,E,Fd):
    plus={0};minus=set()
    while len(plus)+len(minus)<n:
        change=False
        for a,b in E:
            for u,v in ((a,b),(b,a)):
                if u in plus|minus:
                    want=(plus if (u in plus)!=((a,b) in Fd) else minus)
                    if v in (minus if want is plus else plus):return False
                    if v not in want:want.add(v);change=True
        assert change or len(plus)+len(minus)==n
    return all(((u in plus)!=(v in plus))==((u,v) in Fd) for u,v in E)

def balanced_hist(n,E):
    """Enumerate a cut once (contains no vertex 0), then its compatible color maps."""
    N=neigh(n,E);hist=Counter()
    for mask0 in range(1<<(n-1)):
        mask=mask0<<1
        fold=[(u,v) for u,v in E if ((mask>>u)^(mask>>v))&1]
        free=[e for e in E if e not in fold]
        part=list(range(n))
        for u,v in fold:
            a,b=part[u],part[v]
            if a!=b:part=[a if x==b else x for x in part]
        P=sorted(set(part));ida={a:i for i,a in enumerate(P)}
        p=[ida[x] for x in part];m=len(P)
        left=neigh(n,free)
        if any(len(A)!=(len({p[v] for v in A})) for A in left):continue
        S=[set() for _ in P];D=[set() for _ in P]
        bad=False
        for u,v in free:
            if p[u]==p[v]:bad=True;break
            S[p[u]].add(p[v]);S[p[v]].add(p[u])
        if bad:continue
        for A in left:
            for x,y in combinations(A,2):
                D[p[x]].add(p[y]);D[p[y]].add(p[x])
        f=[-1]*m
        def dfs(remaining):
            if not remaining:
                phi=[f[x] for x in p]
                use=[set(N[phi[u]])-{phi[w] for w in left[u]} for u in range(n)]
                def rem(es):
                    if not es:return 1
                    e=min(es,key=lambda uv:len(use[uv[0]]&use[uv[1]]))
                    u,v=e
                    b=0
                    for w in sorted(use[u]&use[v]):
                        use[u].remove(w);use[v].remove(w)
                        b+=rem([x for x in es if x!=e])
                        use[u].add(w);use[v].add(w)
                    return b
                out=rem(fold)
                if out:hist[(len(fold),tuple(phi.count(v) for v in range(n)))]+=out
                return
            k=max(remaining,key=lambda j:(sum(f[x]>=0 for x in S[j]|D[j]),len(S[j]|D[j])))
            for v in range(n):
                if all(f[x]==-1 or f[x] in N[v] for x in S[k]) and all(f[x]!=v for x in D[k]):
                    f[k]=v;dfs([x for x in remaining if x!=k]);f[k]=-1
        dfs(list(range(m)))
    return hist

n=8;C=edges_cycle_square(n);K=product_clique_K2(4)
NC=neigh(n,C);NK=neigh(n,K)
assert all(len(closure(e,NC))==n for e in C)
vertical={(a,a+4) for a in range(4)}
assert all(len(closure(e,NK))==2 for e in vertical)
assert iscut(n,K,vertical) and rank(mat(n,K,vertical),7)==7
assert not iscut(n,C,set(C)) and rank(mat(n,C,set(C)),7)==8
assert rank(mat(n,C,set()),7)==7
F0=factor_colors(n,C);g=aut(n,C)
assert g==16
hist=balanced_hist(n,C)
assert hist=={(0,(1,)*n):g}
p=next(x for x in range(max(3,n*F0//g+1),max(3,n*F0//g+1)+1000)
       if x%2 and all(x%i for i in range(2,isqrt(x)+1)))
M=len(C)
density=F(n*F0-g*p,M**M*p**n)
assert density<0
KH=balanced_hist(n,K)
byfold=Counter()
for (f,phi),k in KH.items():byfold[f]+=k
assert byfold[4]>0
def coeff(H,sign):
    return sum(k*prod(a**v for a,v in zip(sign,m)) for (_,m),k in H.items())
sign=[-1]+[1]*(n-1)
minimum=min(coeff(KH,x) for x in __import__('itertools').product((-1,1),repeat=n))
print("C8^2: labeled edge colorings, automorphisms, sufficient prime:",F0,g,p)
print("C8^2 signed kernel density:",density)
print("K4 prism balanced color maps by fold count:",sorted(byfold.items()))
print("K4 prism leading coefficient for one negative / best sign-only:",coeff(KH,sign),minimum)

FK=factor_colors(n,K)
DK=factor_colors(4,complete(4))
assert DK==6 and DK**2==36
assert byfold=={0:2*factorial(4),4:2*factorial(4)}
# Check the symbolic balanced coefficient by inspecting its multiplicity vectors.
p0=(2,)*4+(0,)*4;p1=(0,)*4+(2,)*4
assert KH=={(0,(1,)*8):2*factorial(4),(4,p0):factorial(4),(4,p1):factorial(4)}
print("K4 prism unbalanced constant coefficient / each oriented neighboring pair:", FK,DK**2)
