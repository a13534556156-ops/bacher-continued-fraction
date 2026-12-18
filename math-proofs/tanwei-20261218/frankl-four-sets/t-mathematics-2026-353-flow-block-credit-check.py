#!/usr/bin/env python3
"""TV #353: exact min-cut separation for #352, and core-cycle controls."""
from collections import deque
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from random import Random

def bits(T):
    while T:
        x=T&-T
        yield x.bit_length()-1
        T^=x

def sub(T):
    P=T
    while True:
        yield P
        if not P:return
        P=(P-1)&T

class Cut:
    def __init__(self,n):
        self.g=[[] for _ in range(n)]
    def edge(self,i,j,c):
        assert isinstance(c,int) and c>=0
        self.g[i].append([j,len(self.g[j]),c])
        self.g[j].append([i,len(self.g[i])-1,0])
    def solve(self,s,t):
        G=self.g;n=len(G); val=0
        src_cap=sum(e[2] for e in G[s])
        while True:
            lev=[-1]*n;lev[s]=0
            q=deque([s])
            while q:
                v=q.popleft()
                for j,rev,c in G[v]:
                    if c and lev[j]<0:
                        lev[j]=lev[v]+1;q.append(j)
            if lev[t]<0:return val,{i for i,b in enumerate(lev) if b>=0}
            it=[0]*n
            def dfs(v,u):
                if v==t:return u
                for i in range(it[v],len(G[v])):
                    it[v]=i
                    e=G[v][i];j,rev,c=e
                    if c and lev[j]==lev[v]+1:
                        x=dfs(j,min(u,c))
                        if x:
                            e[2]-=x;G[j][rev][2]+=x
                            return x
                it[v]=len(G[v])
                return 0
            while True:
                f=dfs(s,src_cap)
                if not f:break
                val+=f

def phi(w,E,W):
    return sum(c*((1<<(W&T).bit_count())-1) for T,c in E)-sum(w[i] for i in bits(W))

def flow(w,E):
    """Return exact max surplus, a maximizing physical mask, and graph sizes."""
    w=list(map(Q,w))
    E=[(T,Q(c)) for T,c in E if T and c]
    assert all(c>=0 for _,c in E) and min(w,default=0)>=0
    D=lcm(*(c.denominator for _,c in E),*(x.denominator for x in w))
    B=0
    for T,c in E:B|=T
    S=list(bits(B)); ix={x:j for j,x in enumerate(S)}
    NC=sum(T.bit_count() for T,c in E)
    NN=len(S)+NC+2
    st=NN-2;en=NN-1;G=Cut(NN);count=0
    z=len(S);base=0
    for T,c0 in E:
        r=T.bit_count();c=int(D*c0)
        for j in range(r):
            lam=c<<(max(0,j-1))
            cap=lam*(r-j)
            G.edge(st,z,cap);base+=cap;count+=1
            for v in bits(T):
                G.edge(z,ix[v],lam);count+=1
            z+=1
    assert z==st
    for i,v in enumerate(S):
        G.edge(i,en,int(D*w[v]));count+=1
    assert base==sum(int(D*c)*((1<<T.bit_count())-1) for T,c in E)
    import sys
    if NN+64>sys.getrecursionlimit():sys.setrecursionlimit(NN+64)
    val,left=G.solve(st,en)
    W=sum(1<<v for i,v in enumerate(S) if i in left)
    assert phi(w,E,W)==Q(base-val,D)
    return Q(base-val,D),W,NN,count

def make_tests(sizes,E,W,A):
    """Generate tests (label, terms, allowance), one representative/base pair."""
    n=sum(sizes);B=[];pos=0
    for b in sizes:
        B.append(((1<<b)-1)<<pos);pos+=b
    mask=[sum(B[i] for i in e) for e in E]
    w=[Q(a) for b,a in zip(sizes,W) for _ in range(b)]
    assert sum(w)>0 and all(x>=0 for x in w)
    assert all(sum(a.get(i,0) for a in A)==x for i,x in enumerate(W))
    assert all(set(e)==set(a) and all(c>=0 for c in a.values()) for e,a in zip(E,A))
    for i,b in enumerate(B):
        z=[(mask[j]^b,sizes[i]*A[j][i]) for j,e in enumerate(E) if i in e]
        yield w,('I',i),z,Q(0)
    bp={p for e in E for p in combinations(sorted(e),2)}
    for i,j in sorted(bp):
        P=(B[i]&-B[i])+(B[j]&-B[j])
        z=[(K^P,A[h][i]+A[h][j]) for h,(K,e) in enumerate(zip(mask,E)) if i in e and j in e]
        yield w,('II',i,j),z,W[i]+W[j]-sum(c for _,c in z)

def certify(sizes,E,W,A):
    rows=maxn=maxa=0
    for w,idx,z,allow in make_tests(sizes,E,W,A):
        val,S,n,a=flow(w,z)
        maxn=max(maxn,n);maxa=max(maxa,a)
        if val>allow:return ('cut',idx,val-allow,S)
        rows+=1
    return ('passes',rows,maxn,maxa)

def core_cycle(k):
    E=[];a=[]
    # Core blocks 0,...,k-1. After those, private singleton stars of eight points.
    for i in range(k):
        j=(i+1)%k
        E.append((i,j));a.append({i:Q(7),j:Q(7)})
        c=k+8*i
        for y in range(c+1,c+8):
            E.append((i,c,y));a.append({i:Q(1),c:Q(2),y:Q(8)})
    return [2]*k+[1]*(8*k),E,[21]*k+[w for i in range(k) for w in (14,8,8,8,8,8,8,8)],a

def single_star(k,m,a,b,c,y):
    E=[];A=[]
    a,b,c,y=map(Q,(a,b,c,y))
    s=b/3
    t=(a-k*s)/m
    for j in range(1,k+1):
        E.append((0,j));A.append({0:s,j:b})
    for j in range(k+2,k+m+2):
        E.append((0,k+1,j));A.append({0:t,k+1:c/m,j:y})
    return [2]*(k+1)+[1]*(m+1),E,[a]+[b]*k+[c]+[y]*m,A

def random_controls():
    rng=Random(353);nt=0;ne=0
    for n in range(2,10):
        for j in range(60):
            E=[(rng.randrange(1,1<<n),Q(rng.randrange(1,9),rng.randrange(1,6)))
               for _ in range(rng.randrange(1,9))]
            w=[Q(rng.randrange(0,45),rng.randrange(1,8)) for _ in range(n)]
            a,T,_,_=flow(w,E)
            assert a==max(phi(w,E,P) for P in range(1<<n))
            nt+=1
    # Check K-pair domination for nontrivial cross-block set K and extension U.
    for k in range(2,9):
        for j in range(80):
            n=k+3;K=(1<<k)-1;U=K|(rng.randrange(8)<<k)
            L=[2,2,2,2,2,2,2,2][:k]
            groups=[i//2 for i in range(n)]
            P=[(1<<a)|(1<<b) for a,b in combinations(range(k),2)
               if groups[a]!=groups[b]]
            if not P:continue
            E=[rng.randrange(1,1<<n) for _ in range(5)]+[K|rng.randrange(1<<n)]
            A=[[Q(rng.randrange(6),rng.randrange(1,6)) for _ in range(n)] for e in E]
            def v(K):
                return sum((1<<((U&e).bit_count()-K.bit_count()))*sum(w[i] for i in bits(K))
                           for e,w in zip(E,A) if e&K==K)
            assert v(K)<=max(v(T) for T in P)
            ne+=1
    print('brute exact surplus tests / pair-domination controls',nt,ne)

if __name__=='__main__':
    random_controls()
    for s in ((6,7,21,7,14,8),(7,4,63,21,28,22)):
        z=certify(*single_star(*s))
        assert z[0]=='passes'
        print('earlier positive star through flow',s[:2],z)
    b=certify(*single_star(6,5,21,7,14,8))
    assert b[0]=='cut'
    print('violated fixed-profile inequality, not a nonFC certificate',b)
    for k in (3,5,12,25,80):
        z=certify(*core_cycle(k))
        assert z[0]=='passes'
        print('exact flow core cycle; physical n',10*k,z)
    n=26
    E=[((1<<n)-1,Q(1))]
    z=flow([1]*n,E)
    assert z[0]==(1<<n)-1-n and z[1]==(1<<n)-1
    print('rank-26 closure instance: nodes, arcs',z[2:])
