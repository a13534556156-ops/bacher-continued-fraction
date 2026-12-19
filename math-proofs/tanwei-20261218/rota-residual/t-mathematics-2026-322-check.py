from collections import deque
from itertools import permutations
from random import Random

def xor(vs):
    z=0
    for v in vs:z^=v
    return z

class F:
    def __init__(self, m, poly):
        self.q=q=1<<m
        def mul(a,b):
            z=0
            while b:
                if b&1:z^=a
                a<<=1
                if a&q:a^=poly
                b>>=1
            return z
        self.T=T=[[mul(a,b) for b in range(q)] for a in range(q)]
        self.J=[0]+[T[i].index(1) for i in range(1,q)]
    def dot(self,a,b):
        return xor(self.T[x][y] for x,y in zip(a,b))
    def madd(self,a,b,k):
        return tuple(x^self.T[k][y] for x,y in zip(a,b))
    def inv(self,A):
        n=len(A)
        M=[tuple(row)+tuple(int(i==j) for j in range(n)) for i,row in enumerate(A)]
        for j in range(n):
            k=next((i for i in range(j,n) if M[i][j]),None)
            if k is None:return None
            M[j],M[k]=M[k],M[j]
            M[j]=tuple(self.T[self.J[M[j][j]]][x] for x in M[j])
            for k in range(n):
                if k!=j and M[k][j]:M[k]=self.madd(M[k],M[j],M[k][j])
        return tuple(row[n:] for row in M)
    def rank(self,rows):
        found={}
        for v in rows:
            v=tuple(v)
            while any(v):
                j=next(i for i,x in enumerate(v) if x)
                if j in found:v=self.madd(v,found[j],v[j])
                else:
                    found[j]=tuple(self.T[self.J[v[j]]][x] for x in v)
                    break
        return len(found)
    def matmul(self,A,B):
        BT=tuple(zip(*B))
        return tuple(tuple(self.dot(a,b) for b in BT) for a in A)


def make(n, rng, G):
    m=n-2; i=0; j=3
    E=[tuple(int(k==p) for k in range(n)) for p in range(n)]
    w,z=E[-2:]
    a=[E[0],E[2],G.madd(E[0],E[2],1),w,E[1],E[3],*E[4:m]]
    b=[G.madd(v,z,1) for v in a]
    C=[E[1],E[3],E[2],E[0],*E[4:m],w,G.madd(z,w,1)]
    assert G.rank(C)==n and all(G.rank(v)==3 for v in zip(a,b,C))
    tries=0
    while True:
        tries+=1
        assert tries<100000
        pool=[tuple(C)]
        for A in range(1,m):
            nxt=(A+1)%m
            seq=[]
            for k in range(n):
                if k==j:continue
                while True:
                    v=[rng.randrange(4) for _ in range(n)]
                    v[A]=v[nxt]
                    v=tuple(v)
                    if G.rank(seq+[v])==len(seq)+1:break
                seq.append(v)
            seq.insert(j,E[A])
            assert G.rank(seq)==n
            pool.append(tuple(seq))
        if all(G.rank(v)==n for v in zip(a,b,*pool)):break
    ell=[G.inv(tuple(zip(*A))) for A in pool]
    assert all(tuple(L[j])==tuple(int(k==A or (A>0 and k==(A+1)%m))
                     for k in range(n)) for A,L in enumerate(ell))
    assert all(not G.dot(L[j],q) for L in ell[1:] for q in (a[j],b[j]))
    u=a[i]
    adj=[]
    for A in range(m):
        if A:
            adj.append(tuple(B for B in range(m) if G.dot(ell[A][j],pool[B][j])))
        else:
            def det(t):
                x,y=G.dot(ell[0][i],u),G.dot(ell[0][j],u)
                X,Y=G.dot(ell[0][i],t),G.dot(ell[0][j],t)
                return G.T[x][Y]^G.T[y][X]
            adj.append(tuple(B for B in range(m) if det(pool[B][j])))
            assert det(a[j])==det(b[j])==0
    assert adj[0]==(1,) and all(set(adj[A])=={A,(A+1)%m} for A in range(1,m))
    q=deque([(B,1) for B in adj[0]])
    seen=set(adj[0])
    while q:
        A,d=q.popleft()
        if A==0:break
        for B in adj[A]:
            if B not in seen:
                seen.add(B)
                q.append((B,d+1))
    assert d==m
    if n<=9:
        perms=tuple(p for p in permutations(range(m)) if all(B in adj[A] for A,B in enumerate(p)))
        assert perms==(tuple((A+1)%m for A in range(m)),)
    new=[list(A) for A in pool]
    new[0][i]=u
    for A in range(m):new[A][j]=pool[(A+1)%m][j]
    passing=0; outside=a.index(E[1])
    for toggle in (0,1):
        x=list(a);x[i]=b[i]
        if toggle:x[outside]=b[outside]
        y=[C[i] if k==i else (b[k] if x[k]==a[k] else a[k]) for k in range(n)]
        assert G.rank(x)==n
        if G.rank(y)==n:
            assert all(G.rank(col)==n for col in [*new,x,y])
            assert all(sorted(old)==sorted(v) for old,v in zip(zip(a,b,*pool),zip(x,y,*new)))
            passing+=1
    assert passing==1
    assert sum(u!=v for A,B in zip(pool,new) for u,v in zip(A,B))==m+1
    print(f"GF(4), n={n}: all bases verified, shortest cycle {m}, exact slots {m+1}, fill attempts {tries}, permutations checked={n<=9}")

if __name__=="__main__":
    G=F(2,0b111)
    for n in (6,7,8,9,10,12,14):
        make(n,Random(322+n),G)
