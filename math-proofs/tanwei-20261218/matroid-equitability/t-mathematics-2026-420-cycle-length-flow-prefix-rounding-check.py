"""Tanwei #420: stdlib exact network rounding and cyclic obstructions."""
from fractions import Fraction as Q
from itertools import product
from collections import deque
import random

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def null(H,n):
    R={}
    for r in H:
        w=list(map(Q,r))
        for j,u in sorted(R.items()):
            if w[j]:
                a=w[j];w=[x-a*y for x,y in zip(w,u)]
        p=next((i for i,x in enumerate(w) if x),None)
        if p is None:continue
        c=w[p];w=[x/c for x in w]
        for j,d in list(R.items()):
            if d[p]:
                c=d[p];R[j]=[x-c*y for x,y in zip(d,w)]
        R[p]=w
        if len(R)==n:return None
    j=next(i for i in range(n) if i not in R)
    y=[Q(0)]*n;y[j]=Q(1)
    for p,w in R.items():y[p]=-w[j]
    return y

def signface(inc,z,rows,c):
    y=z[:];n=len(z)
    assert all(dot(a,y).denominator==1 for a in inc)
    while (F:=[i for i,t in enumerate(y) if 0<t<1]):
        D=null([[a[i] for i in F] for a in inc+rows],len(F))
        if D is None:break
        if sum(c[i]*v for i,v in zip(F,D))>0:D=[-v for v in D]
        t=min((1-y[i])/v if v>0 else -y[i]/v for i,v in zip(F,D) if v)
        for i,v in zip(F,D):y[i]+=t*v
    assert all(dot(a,y)==dot(a,z) for a in inc+rows)
    assert dot(c,y)<=dot(c,z)
    return y

def incidence(edges):
    V=sorted(set(v for e in edges for v in e))
    return [tuple(int(b==v)-int(a==v) for a,b in edges) for v in V]

def no_bridges(E,S):
    for i in S:
        a,b=E[i];seen={a};Q=[a]
        for u in Q:
            for j in S-{i}:
                x,y=E[j];v=x if u==y else y if u==x else None
                if v is not None and v not in seen:seen.add(v);Q.append(v)
        assert b in seen

def prefixdiff(X,Y,O,W):
    M=0
    for p,w in zip(O,W):
        h=0
        for i in p:
            h+=w[i]*(Y[i]-X[i]);M=max(M,abs(h))
    return M

def packrow(n,P,w):
    S=set(P);return tuple(w[i] if i in S else 0 for i in range(n))

def roundnet(edges,x,O,W,c,L):
    n=len(edges);q=len(O);A=incidence(edges)
    base=[t.__floor__() for t in x];z=[t-b for t,b in zip(x,base)]
    f0={i for i,t in enumerate(z) if t}
    mu=sum(min(y,1-y) for y in z)
    no_bridges(edges,f0)
    step=L*q;R=[];s=[1 if u<=Q(1,2) else -1 for u in z]
    for t,o in enumerate(O):
        batch=[];v=0
        for i in [e for e in o if e in f0]+[None]:
            if i is not None:batch.append(i);v+=min(z[i],1-z[i])
            if (i is None and batch) or (i is not None and v>=step):
                assert v<=step+Q(1,2)
                R+= [packrow(n,batch,s),packrow(n,batch,W[t])]
                batch=[];v=0
    assert len(R)<=2*mu/L+2*q if L else not R
    y=signface(A,z,R,c)
    assert prefixdiff(z,y,O,W)<=2*step+1
    F={i for i,t in enumerate(y) if 0<t<1}
    o=[len(f0),len(F)]
    assert len(F)<=L*len(R)
    rounds=0
    while len(F)>2*step:
        no_bridges(edges,F);R=[]
        for t,p in enumerate(O):
            P=[i for i in p if i in F]
            for j in range(0,len(P)-2*step+1,2*step):
                R.append(packrow(n,P[j:j+2*step],W[t]))
        Y=signface(A,y,R,c);assert prefixdiff(y,Y,O,W)<=2*step-1
        G={i for i,t in enumerate(Y) if 0<t<1}
        assert len(G)<=L*len(R) and len(G)*2<=len(F)
        F=G;y=Y;rounds+=1;o.append(len(F))
    Z=signface(A,y,[],c)
    assert all(t in (0,1) for t in Z)
    Y=[a+b for a,b in zip(base,Z)]
    assert all(dot(a,x)==dot(a,Y) for a in A)
    assert dot(c,Y)<=dot(c,x)
    e=prefixdiff(x,Y,O,W)
    assert e<=4*step+1+(2*step-1)*rounds
    return o,mu,Y,e

def cycles(s,N):
    E=[]
    for j in range(N):
        a=2*s*j
        for i in range(s):
            E.append((a+2*i,a+2*i+1));E.append((a+2*((i+1)%s),a+2*i+1))
    return E

def upper_tests():
    rng=random.Random(420);cases=[]
    for s,N,k,q in [(2,15,2,1),(4,11,2,1),(3,8,3,2),(2,21,101,3),(5,5,11,2)]:
        E=cycles(s,N);x=[Q(1,k) if i%2==0 else 1-Q(1,k) for i in range(len(E))]
        cases.append((E,x,2*s,q,"cycles-DAG"))
    for n,k,q in [(13,53,2),(16,17,3),(22,2,1)]:
        E=[(i,j+2) for j in range(n) for i in (0,1)]
        x=[(Q(j%2,1)+(-1)**(j%2)*Q(1,k)) if i==0 else
           (1-Q(j%2,1)-(-1)**(j%2)*Q(1,k)) for j in range(n) for i in (0,1)]
        if n%2:x[-2:]=[1,0]
        cases.append((E,x,4,q,"overlapping-K2n"))
    E=[(0,1),(1,2),(0,2),(1,3),(3,2),(2,4),(4,0)]
    x=[Q(2)+a for a in [Q(2,7),Q(2,7)-Q(3,11),-Q(2,7),
                         Q(3,11),Q(3,11),Q(0),Q(0)]]
    cases.append((E,x,4,2,"signed-circulations-on-integer-offsets"))
    out=[]
    for E,x,L,q,name in cases:
        n=len(E);o=[rng.sample(range(n),n) for _ in range(q)]
        if name=="cycles-DAG" and n==88:o=[list(range(n))]
        w=[[Q(rng.randint(-5,5),5) for i in range(n)] for t in range(q)]
        c=[rng.randrange(-11,12) for _ in E]
        sizes,mu,Z,err=roundnet(E,x,o,w,c,L)
        out.append((name,n,L,q,str(mu),sizes,str(err)))
    return out

def packet_tree(d,k,h):
    n=0;D={}
    def build(t,sign):
        nonlocal n
        if len(t)==d:
            z=h if sign>0 else k-h
            D[t]=list(range(n,n+z));n+=z;return
        for j,a in enumerate((sign,sign,-sign)):build(t+(j,),a)
    build((),1);return D,n

def order(D,pi):
    idx={j:i for i,j in enumerate(pi)}
    return [i for a in sorted(D,key=lambda z:tuple(idx[x] for x in z)) for i in D[a]]

def fold(E,n,s,P,parallel_p=1,parallel_q=1):
    # Uses 2 phases, one physically encoded order. The optional positive
    # and negative multiplicities simulate an arbitrary number of bases.
    a=s//2;R=[]
    for k,(U,V) in enumerate([(P[0],P[1]),(P[2],P[2])]):
        J=range(a) if k==0 else range(a,s)
        R +=[(i,2*j,t) for i in U for j in J for t in range(parallel_p)]
        R +=[(i,2*j+1,t) for i in reversed(V) for j in J for t in range(parallel_q)]
    assert len(R)==n*s*(parallel_p+parallel_q)
    assert len(set(R))==len(R)
    return R

def ternary_witness(D,p,u,k,d):
    S={a:sum(k*u[e]-p for e in B) for a,B in D.items()}
    for r in range(d-1,-1,-1):
        for a in product(range(3),repeat=r):S[a]=sum(S[a+(i,)] for i in range(3))
    assert all(abs(z)>=min(p,k-p) for z in S.values())
    a=();z=0
    for i in range(d):
        v=S[a+(2,)];a+=(0 if v>0 else 1,);z+=abs(v)
    return D[a][0],z

def lower_tests():
    rng=random.Random(4202);out=[]
    for s,k,d in [(2,2,2),(3,3,2),(4,7,2),(6,17,3),(2,71,2)]:
        for mode in ("one-round","k-decomposition"):
            p=1 if mode=="one-round" else k//2
            h=k//2 if mode=="one-round" else 1
            D,n=packet_tree(d,k,h);E=cycles(s,n)
            P=[order(D,pi) for pi in [(0,1,2),(0,2,1),(2,0,1)]]
            L=(fold(E,n,s,P) if mode=="one-round" else fold(E,n,s,P,p,k-p))
            R=product((0,1),repeat=n) if n<=9 else (tuple(rng.randrange(2) for _ in range(n)) for _ in range(20))
            count=0
            for u in R:
                e,z=ternary_witness(D,p,u,k,d)
                v=[sum(k*u[i]-p for i in O[:O.index(e)]) for O in P]
                assert max(map(abs,v))*4>=z
                q=0;peak=0
                for a,j,t in L:
                    if mode=="one-round":
                        q+=(k*u[a]-1)*(-1 if j%2 else 1)
                    else:
                        q+=k*int(t==0 and ((j%2==0)==bool(u[a])))-1
                    peak=max(peak,abs(q))
                assert q==0 and peak>=s//2*max(map(abs,v))
                count+=1
            out.append((mode,2*s,k,d,n,count))
    return out

def forest_bundle_control(k=5):
    # A tree of four bundles with capacities per colour (2,1,3,2).
    V=[(0,1,2),(1,2,1),(1,3,3),(3,4,2)]
    E=[(a,b) for a,b,s in V for _ in range(k*s)]
    N=sum(s for a,b,s in V)
    x=[Q(1,k)]*len(E);A=incidence(E)
    assert all(dot(z,x).denominator==1 for z in A)
    c=list(range(len(E)));P,mu,Y,e=roundnet(E,x,[list(range(len(E)))],
                                           [[1]*len(E)],c,2)
    i=0
    for a,b,s in V:
        assert sum(Y[i:i+k*s])==s;i+=k*s
    return N,len(E),str(mu),P,str(e)

def decompose_check():
    rng=random.Random(4208);out=[]
    for k,s,N in [(3,2,3),(5,3,2),(7,2,4)]:
        E=[e for j,e in enumerate(cycles(s,N))
             for _ in range(k//2 if j%2==0 else k-k//2)]
        n=len(E);U=set(range(n));o=[rng.sample(range(n),n) for t in range(2)]
        q=[];work=0
        def go(F,k):
            nonlocal work
            if k==1:q.append(F);return
            L=sorted(F);I={e:i for i,e in enumerate(L)};a=k//2
            Z,Y,V,F1=roundnet([E[e] for e in L],[Q(a,k)]*len(L),
                               [[I[e] for e in p if e in I] for p in o],
                               [[1]*len(L) for p in o],[0]*len(L),2*s)
            P={e for e,w in zip(L,V) if w};work+=1
            go(P,a);go(F-P,k-a)
        go(U,k)
        A=incidence(E);
        assert len(q)==k and sum(map(len,q))==len(U) and set.union(*q)==U
        assert all(sum(a[i] for i in S)==sum(a)//k for a in A for S in q)
        err=max(prefixdiff([Q(1,k)]*n,[int(i in S) for i in range(n)],o,[[1]*n]*2) for S in q)
        out.append((k,2*s,N,n,work,str(err)))
    return out

def short_basis_wrong_parameter():
    m=20;E=[(i,(i+1)%m) for i in range(m)]
    E +=[(m,i) if i%2==0 else (i,m) for i in range(m)]
    d=Q(1,4*m);x=[Q(1,2)+(d if i%2==0 else 0) for i in range(m)]+[d]*m
    assert set(dot(a,x) for a in incidence(E))=={0}
    C=[0]*m+[1]*m
    Z,mu,Y,err=roundnet(E,x,[list(range(2*m))],[[1]*(2*m)],C,m)
    assert dot(C,x)==Q(1,4) and dot(C,Y)==0
    assert all(Y[i]==Y[0] for i in range(m))
    floor=Q(m,2)-Q(m,2)*d
    assert abs(sum(Y[:m])-sum(x[:m]))>=floor
    # The spanning tree formed by all spokes has rim-edge fundamental cycles of length 3.
    assert all(E[m+i] in ((m,i),(i,m)) for i in range(m))
    return m,3,str(mu),str(floor),str(err)

if __name__=="__main__":
    print("upper exact circulation controls",upper_tests())
    print("prefix cycle lower controls",lower_tests())
    print("forest bundles control",forest_bundle_control())
    print("all-k common basis upper decomposition",decompose_check())
    print("short-cycle-basis countercontrol",short_basis_wrong_parameter())
