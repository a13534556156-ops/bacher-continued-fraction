"""Tanwei #419: exact-rational small rank oracle / fractional-mass replay."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
import random

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def unit(n,i,sign=1):return tuple(sign*(i==j) for j in range(n))

def kernel(rows,n):
    # Row-reduced, independent dictionary with unit pivot.
    R={}
    for row in rows:
        a=list(map(F,row))
        for p,b in sorted(R.items()):
            if a[p]:
                t=a[p]
                a=[x-t*y for x,y in zip(a,b)]
        p=next((i for i,v in enumerate(a) if v),None)
        if p is None:continue
        z=a[p];a=[x/z for x in a]
        for j,b in list(R.items()):
            if b[p]:
                t=b[p];R[j]=[x-t*y for x,y in zip(b,a)]
        R[p]=a
        if len(R)==n:return None
    free=next(j for j in range(n) if j not in R)
    u=[F(0)]*n;u[free]=F(1)
    for p,a in R.items():u[p]=-a[free]
    return u

def endpoint(x,H,G,c):
    # G is the actual chosen description of the base polytope.
    # Keep all already tight inequalities; advance to another one each move.
    n=len(x);x=list(x)
    while True:
        active=[]
        for a,b in G:
            dd=b-dot(a,x)
            assert dd>=0
            if not dd:active.append(a)
        v=kernel(H+active,n)
        if v is None:return x
        if dot(c,v)>0:v=[-z for z in v]
        step=[]
        for a,b in G:
            d=dot(a,v)
            if d>0:
                t=(b-dot(a,x))/d
                assert t>0
                step.append(t)
        t=min(step);x=[z+t*u for z,u in zip(x,v)]

def inflate(n,parts=None,Bases=None):
    G=[(unit(n,i),1) for i in range(n)]+[(unit(n,i,-1),0) for i in range(n)]
    if parts is not None:
        for P,r in parts:
            a=tuple(int(i in P) for i in range(n))
            G.append((a,r));G.append((tuple(-x for x in a),-r))
    else:
        r=len(Bases[0]);a=(1,)*n
        G.extend([(a,r),(tuple(-x for x in a),-r)])
        for bits in range(1,1<<n):
            a=tuple((bits>>i)&1 for i in range(n))
            G.append((a,max(sum(a[e] for e in B) for B in Bases)))
    return G

def prefix_form(n,P,w):
    S=set(P);return tuple(w[i] if i in S else 0 for i in range(n))

def verify(old,new,orders,W,C):
    ans=F(0)
    for O,w in zip(orders,W):
        s=F(0)
        for e in O:
            s+=w[e]*(new[e]-old[e])
            ans=max(ans,abs(s))
    assert ans<=C
    return ans

def round_mass(x,G,c,O,W):
    n=len(x);q=len(O);m=sum(min(t,1-t) for t in x)
    y=x[:];fixed={i for i,e in enumerate(y) if e in (0,1)}
    s=[1 if t<=F(1,2) else -1 for t in x]
    H=[];counts=[n-len(fixed)]
    for j,o in enumerate(O):
        P=[];d=F(0)
        seq=[i for i in o if i not in fixed]
        for i in seq+[None]:
            if i is not None:P.append(i);d+=min(x[i],1-x[i])
            if (i is None and P) or (i is not None and d>=q):
                assert d<=q+F(1,2)
                H.append(prefix_form(n,P,s));H.append(prefix_form(n,P,W[j]))
                P=[];d=F(0)
    assert len(H)<=2*(m+q)
    if H:
        z=endpoint(y,H,G,c)
        assert dot(c,z)<=dot(c,y)
        assert all(dot(a,z)==dot(a,y) for a in H)
        verify(y,z,O,W,2*q+1);y=z
    cnt=sum(t not in (0,1) for t in y);counts.append(cnt)
    assert cnt<=4*(m+q)
    moves=0
    while cnt>4*q:
        A={i for i,t in enumerate(y) if t not in (0,1)};H=[];L=4*q
        for j,o in enumerate(O):
            A0=[e for e in o if e in A]
            for i in range(0,len(A0)-L+1,L):H.append(prefix_form(n,A0[i:i+L],W[j]))
        z=endpoint(y,H,G,c)
        assert dot(c,z)<=dot(c,y) and all(dot(a,z)==dot(a,y) for a in H)
        new=sum(t not in (0,1) for t in z)
        assert new*2<=cnt
        verify(y,z,O,W,L-1);cnt=new;y=z;counts.append(cnt);moves+=1
    z=endpoint(y,[],G,c);assert all(t in (0,1) for t in z)
    assert dot(c,z)<=dot(c,x)
    err=verify(x,z,O,W,6*q+1+(4*q-1)*moves)
    return m,counts,z,err

def independent_binary(S,F0):
    B={}
    for i in S:
        a=F0[i]
        while a:
            j=a.bit_length()-1
            if j in B:a^=B[j]
            else:B[j]=a;break
        if not a:return False
    return True

def uniform_trials():
    rng=random.Random(419);out=[]
    specs=[(1,[1]*4,[10]*4,240),(2,[2,1,3],[14,9,12],25),
           (2,[4,2],[9,6],12),(3,[2,3],[13,9],4),(2,[8],[16],2)]
    for q,R,S,D in specs:
        n=sum(S);parts=[];z=0;x=[]
        for r,k in zip(R,S):
            parts.append((set(range(z,z+k)),r));z+=k
            x.extend([1-F(k-r,D*k)]*r+[F(r,D*k)]*(k-r))
        O=[rng.sample(range(n),n) for _ in range(q)]
        W=[[F(rng.randrange(-8,9),8) for _ in range(n)] for _ in O]
        c=[rng.randrange(-7,9) for i in range(n)]
        m,C,y,e=round_mass(x,inflate(n,parts),c,O,W)
        assert all(sum(y[e] for e in S)==r for S,r in parts)
        out.append((n,sum(R),q,str(m),C,str(e)))
    return out

def matroid_trials():
    rng=random.Random(4199);out=[]
    for n,r,name,Bases in [
      (7,3,"binary Fano",[set(T) for T in combinations(range(7),3)
                          if independent_binary(T,list(range(1,8)))]),
      (8,4,"Vamos",[set(T) for T in combinations(range(8),4)
                    if set(T) not in ({0,1,2,3},{0,1,4,5},{0,1,6,7},
                                      {2,3,4,5},{2,3,6,7})])]:
        G=inflate(n,None,Bases)
        for t in range(3):
            B=rng.choice(Bases);mix=[rng.choice(Bases) for j in range(4)]
            q=t+1
            x=[F(int(e in B)*9,10)+F(sum(e in Z for Z in mix),40) for e in range(n)]
            O=[rng.sample(range(n),n) for _ in range(q)]
            W=[[F(rng.randrange(-8,9),8) for _ in range(n)] for _ in O]
            c=[rng.randrange(-7,9) for i in range(n)]
            m,C,y,e=round_mass(x,G,c,O,W)
            assert {i for i,t in enumerate(y) if t} in Bases
            out.append((name,q,str(m),C,str(e)))
    return out

def packet_set(d,k):
    n=0;D={}
    def go(t,s):
        nonlocal n
        if len(t)==d:
            a=k//2 if s==1 else k-k//2
            D[t]=list(range(n,n+a));n+=a;return
        for j,z in enumerate((s,s,-s)):go(t+(j,),z)
    go((),1);return D,n

def order(D,sigma):
    p={x:i for i,x in enumerate(sigma)}
    return [i for z in sorted(D,key=lambda z:tuple(p[a] for a in z)) for i in D[z]]

def lower_check():
    rng=random.Random(4198);out=[]
    for k,d in [(2,1),(2,2),(3,2),(4,2),(7,3),(17,4),(101,3)]:
        D,n=packet_set(d,k)
        assert 2*n==k*3**d+(2*(k//2)-k)
        O=[order(D,T) for T in [(0,1,2),(0,2,1),(2,0,1)]]
        tests=product((0,1),repeat=n) if n<=12 else (tuple(rng.randrange(2) for _ in range(n)) for _ in range(40))
        many=0
        for v in tests:
            S={a:sum(k*v[e]-1 for e in P) for a,P in D.items()}
            for j in range(d-1,-1,-1):
                for a in product(range(3),repeat=j):
                    S[a]=sum(S[a+(i,)] for i in range(3))
            assert all(abs(z)>=k//2 for z in S.values())
            A=();a1=a2=0
            for i in range(d):
                z=S[A+(2,)]
                if z>0:a1+=z;A+=(0,)
                else:a2+=z;A+=(1,)
            t=[sum(k*v[e]-1 for e in P[:P.index(D[A][0])]) for P in O]
            assert t[2]-t[1]==a1 and t[1]-t[0]==a2
            assert 4*max(map(abs,t))>=d*(k//2)
            # Fold the two true basis endpoint orders and check all signed prefix values.
            Y=[]
            for A,B in [(O[0],O[1]),(O[2],O[2])]:
                zz=0
                for e,s in [(e,1) for e in A]+[(e,-1) for e in reversed(B)]:
                    zz+=s*(k*v[e]-1);Y.append(zz)
                assert zz==0
            assert max(map(abs,Y))>=max(map(abs,t))
            many+=1
        out.append((k,d,n,str(F(2*n,k)),many))
    return out

def costs_force_jump():
    p=F(1,2001)
    x=[1-p,p]
    c=[1,0]
    z=round_mass(x,inflate(2,[({0,1},1)]),c,[[0,1]],[[1,1]])
    assert z[2]==[0,1] and z[3]==1-p
    return str(z[0]),str(z[3])


def multiple_float_rounds():
    n=32;P=[({i,i+1},1) for i in range(0,n,2)]
    x=[F(1,2)]*n;w=[F(1) if i%2==0 else F(i,2*n) for i in range(n)]
    m,count,y,err=round_mass(x,inflate(n,P),[i*i for i in range(n)],[list(range(n))],[w])
    assert count[:2]==[n,n] and len(count)>=4
    assert all(sum(y[e] for e in S)==1 for S,_ in P)
    return count,str(err)

if __name__=="__main__":
    print("uniform-partition sparsify heights",uniform_trials())
    print("repeated post-sparsification float",multiple_float_rounds())
    print("nonpartition exact-rational controls",matroid_trials())
    print("high-confidence lower controls",lower_check())
    print("cost obstruction near an integral point",costs_force_jump())
