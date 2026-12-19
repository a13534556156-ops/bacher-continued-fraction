"""TV #320–321: stdlib exact finite-field construction and two-anchor replay."""
from collections import deque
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

def active_girth(adj,t):
    hit=[]
    for i in range(t):
        Q=deque([(i,0)]); seen={i}
        while Q:
            v,k=Q.popleft()
            if i in adj[v]:
                hit.append(k+1);break
            for w in adj[v]:
                if w not in seen:
                    seen.add(w);Q.append((w,k+1))
    return min(hit) if hit else None

def setup(r):
    t=3*r-2
    if t%2==0:t+=1
    s=2*r-2; n=t+s
    I=tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
    vec=lambda *js:tuple(sum(i==j for j in js)%2 for i in range(n))
    delta=vec(n-2,n-1)
    a=tuple([vec((i-1)%t,(i-2)%t) for i in range(t)]+[vec(t-2)]+list(I[t:n-2])+[vec(n-2,n-3)])
    assert len(a)==n
    return t,s,n,I,delta,a

def check(r,G,seed,refindex=0):
    t,s,n,I,delta,a=setup(r)
    assert G.q>n
    rng=Random(seed)
    b=tuple(G.madd(v,delta,1) for v in a)
    indep_idx=tuple(i for i in range(n) if i!=t-1)
    Q=tuple(zip(*(tuple(a[i] for i in indep_idx)+(delta,))))
    QI=G.inv(Q);assert QI is not None
    make_eval=lambda values,d:tuple(values[i] for i in indep_idx)+(d,)
    E=[]
    for i in range(t):
        v=[0]*n;v[(i+1)%t]=v[(i+2)%t]=1
        if i==refindex:v[t]=1
        E.append(make_eval(v,0))
    for j in range(s-1):
        v=[0]*n;v[t+j+1]=1
        E.append(make_eval(v,0))
    E.append(make_eval([0]*n,1))
    ref=G.matmul(E,QI)
    assert G.inv(ref) is not None
    def allowed(i,row):
        v=tuple(G.dot(row,u) for u in a)
        d=G.dot(row,delta)
        if i<t:
            opts={(i+1)%t,(i+2)%t,(i+3)%t,t,t+1}
            return d==0 and all(not x or j in opts for j,x in enumerate(v))
        if i<n-2:
            return d==0 and all(not x or j in (i+1,i+2) for j,x in enumerate(v))
        return True
    assert all(allowed(i,row) for i,row in enumerate(I))
    assert all(allowed(i,ref[i]) and allowed(i,ref[(i+1)%n]) for i in range(n))
    rows=[[a[i],b[i],I[i]] for i in range(n)]
    assert all(G.rank(row)==3 for row in rows)
    gs=[]
    def check_seed(L):
        ev=tuple(tuple(G.dot(row,u) for u in a) for row in L)
        d=tuple(G.dot(row,delta) for row in L)
        adj=tuple(tuple(j for j,x in enumerate(row) if x or x^d[i]) for i,row in enumerate(ev))
        g=active_girth(adj,t)
        assert g is None or g>=r
        if g is not None:gs.append(g)
    check_seed(I)
    pool=[(I,I)]
    attempts=0
    for k in range(n-3):
        while True:
            attempts+=1
            assert attempts<20000
            L=tuple(G.madd(ref[i],ref[(i+1)%n],rng.randrange(G.q)) for i in range(n))
            LI=G.inv(L)
            if LI is None:continue
            c=tuple(zip(*LI))
            if any(G.rank(old+[v])!=len(old)+1 for old,v in zip(rows,c)):continue
            for old,v in zip(rows,c):old.append(v)
            assert all(allowed(i,row) for i,row in enumerate(L))
            assert G.matmul(L,LI)==I
            check_seed(L)
            pool.append((c,L))
            break
    assert all(G.rank(row)==n for row in rows)
    assert all(G.rank(col)==n for col in list(zip(*rows))[2:])
    X=list(a);X[0]=b[0]
    S=set(range(0,t,2))
    C=[(b[i] if X[i]==a[i] else a[i]) if i in S else I[i] for i in range(n)]
    Y=[I[i] if i in S else (b[i] if X[i]==a[i] else a[i]) for i in range(n)]
    assert all(G.rank(col)==n for col in (X,Y,C))
    assert all(sorted(vs)==sorted(row[:3]) for vs,row in zip(zip(X,Y,C),rows))
    print(f"r={r}, n={n}, q={G.q}: all {n-2} anchors certified, "
          f"min finite active support cycle {min(gs)}, "
          f"explicit {len(S)}-slot repair, {attempts} candidate draws")
    # #321: select any guaranteed reference-friendly active slot j.
    h=t-2
    j=next(j for j in range(t) if j not in (h,refindex) and (j+1)%t not in (h,refindex))
    i=(j+1)%t
    assert all(L[j][j]==1 for _,L in pool[1:])
    assert all(G.dot(L[k],a[k])==0 and G.dot(L[k],delta)==0
       for _,L in pool for k in range(t))
    # Row j spans; a_j,b_j,e_j all have vanishing i-th original coordinate.
    assert a[j][i]==0 and b[j][i]==0 and I[j][i]==0
    helper=next(k for k in range(1,len(pool)) if pool[k][0][j][i]!=0)
    D,L=pool[helper]
    ca=list(I);db=list(D)
    ca[j]=D[j];db[j]=I[j];ca[i]=a[i]
    assert G.rank(ca)==G.rank(db)==n
    options=[]
    for flip in (False,True):
        x=list(a);x[i]=b[i]
        if flip:x[t]=b[t]
        y=[I[i] if k==i else (b[k] if x[k]==a[k] else a[k]) for k in range(n)]
        assert G.rank(x)==n
        if G.rank(y)==n:
            assert all(sorted(vs)==sorted((a[k],b[k],I[k],D[k]))
                       for k,vs in enumerate(zip(x,y,ca,db)))
            options.append(flip)
    assert len(options)==1
    diffC={k for k in range(n) if ca[k]!=I[k]}
    diffD={k for k in range(n) if db[k]!=D[k]}
    assert len(diffC|diffD)==2 and len(diffC)+len(diffD)==3
    print(f" #321: reference={refindex}, helper={helper}, colors=({j},{i}); "
          f"2 colors, 3 changed anchor slots; flip external={options[0]}")
    return n-2

if __name__=='__main__':
    F16=F(4,0b10011)
    F32=F(5,0b100101)
    F64=F(6,0b1000011)
    total=0
    for r,G in ((3,F16),(4,F32),(5,F32),(6,F32),(7,F32),(8,F64)):
        total+=check(r,G,320+r)
    total_ref=sum(check(3,F16,400+j,j) for j in range(7))
    print(f"{total+total_ref} total completed anchors: all input/output bases, support bounds and two-anchor repairs checked.")
