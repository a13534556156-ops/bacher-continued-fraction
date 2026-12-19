"""Tanwei #418: exact rational replay; Python 3 stdlib only."""
from fractions import Fraction as Q
from itertools import product
import random

def null(rows,n):
    M=[[Q(x) for x in row] for row in rows];pivot=[]
    for j in range(n):
        c=next((i for i in range(len(pivot),len(M)) if M[i][j]),None)
        if c is None:continue
        v=len(pivot);M[c],M[v]=M[v],M[c]
        z=M[v][j];M[v]=[x/z for x in M[v]]
        for i in range(len(M)):
            if i!=v and M[i][j]:
                z=M[i][j];M[i]=[a-z*b for a,b in zip(M[i],M[v])]
        pivot.append(j)
    if len(pivot)==n:return None
    q=next(i for i in range(n) if i not in pivot)
    a=[Q(0)]*n;a[q]=Q(1)
    for i,p in enumerate(pivot):a[p]=-M[i][q]
    return a

def sample_half(E,blocks,orders,a,h,w=None,cost=None):
    T=len(orders);K=4*T;x={e:Q(a,h) for e in E};stages=0
    def w0(t,e):return 1 if w is None else w[t][e]
    def c0(e):return 0 if cost is None else cost[e]
    while (F:=[e for e in sorted(E) if 0<x[e]<1]):
        old=x.copy();f=len(F);G=set(F)
        rows=[]
        for U in blocks:
            B=U&G
            if B:
                assert len(B)>=2
                rows.append({e:1 for e in B})
        assert len(rows)<=f//2
        for j,O in enumerate(orders):
            seq=[e for e in O if e in G]
            assert len(seq)==f
            for i in range(0,f-K+1,K):
                rows.append({e:w0(j,e) for e in seq[i:i+K]})
        assert len(rows)*4<=3*f
        while len(F)>len(rows):
            v=null([[r.get(e,0) for e in F] for r in rows],len(F))
            assert v is not None
            if sum(c0(e)*z for e,z in zip(F,v))>0:v=[-z for z in v]
            lam=min((1-x[e])/z if z>0 else -x[e]/z for e,z in zip(F,v) if z)
            for e,z in zip(F,v):x[e]+=lam*z
            F=[e for e in F if 0<x[e]<1]
        assert len(F)*4<=3*f
        for j,O in enumerate(orders):
            d=0
            for e in O:
                if e in E:d+=w0(j,e)*(x[e]-old[e])
                assert abs(d)<=K-1
        stages+=1
    V={e for e in E if x[e]}
    assert all(h*len(U&V)==a*len(U&E) for U in blocks)
    assert sum(c0(e)*x[e] for e in E)<=Q(a,h)*sum(c0(e) for e in E)
    return V,stages

def pack(E,blocks,orders,k,w=None):
    if k==1:return [E],0
    a=k//2
    U,s=sample_half(E,blocks,orders,a,k,w)
    L,t=pack(U,blocks,orders,a,w)
    R,u=pack(E-U,blocks,orders,k-a,w)
    return L+R,s+t+u

def upper_controls():
    R=random.Random(418);res=[]
    for k,rs,q in [(2,[1]*12,2),(3,[1]*9,2),(5,[1,2,1,2,3],2),
                   (6,[2,1,2,3,2],3),(9,[1,3,2,4],2),(11,[1,2,2,3],3)]:
        U=set(range(k*sum(rs)));E=sorted(U)
        R.shuffle(E);B=[];z=0
        for r in rs:B.append(set(E[z:z+k*r]));z+=k*r
        O=[R.sample(E,len(E)) for _ in range(q)]
        W=[{e:Q(R.randrange(-5,6),5) for e in U} for _ in O]
        P,s=pack(U,B,O,k,W)
        assert len(P)==k and set.union(*P)==U and sum(map(len,P))==len(U)
        assert all(len(A&b)==r for A in P for r,b in zip(rs,B))
        cost={e:R.randrange(-10,11) for e in U}
        T,st=sample_half(U,B,O,k//2,k,W,cost)
        assert sum(cost[e] for e in T)<=Q(k//2,k)*sum(cost.values())
        err=0
        for j,O0 in enumerate(O):
            for A in P:
                x=0
                for e in O0:
                    x+=W[j][e]*(int(e in A)-Q(1,k))
                    err=max(err,abs(x))
        res.append((k,sum(rs),q,s,st,str(err)))
    return res

def packets_of_tree(d,k,mode):
    count=0;D={}
    def go(t,s):
        nonlocal count
        if len(t)==d:
            m=1 if mode=="single" or s==1 else k-1
            D[t]=list(range(count,count+m));count+=m;return
        for j,s1 in enumerate((s,s,-s)):go(t+(j,),s1)
    go((),1);return D,count

ORDERS=[(0,1,2),(0,2,1),(2,0,1)]
def perm_of_packets(D,o):
    inv={z:i for i,z in enumerate(o)}
    return [j for T in sorted(D,key=lambda t:tuple(inv[i] for i in t)) for j in D[T]]

def lower_certificate(D,u,k,d,mode):
    p=k//2;S={}
    for a,L in D.items():S[a]=sum(k*u[i]-p for i in L)
    for i in range(d-1,-1,-1):
        for z in product(range(3),repeat=i):S[z]=sum(S[z+(i,)] for i in range(3))
    c=Q(1,3) if mode=="residues" else Q(1,4)
    assert all(abs(x)>=k*c for x in S.values())
    a=();vpos=0;vneg=0
    for i in range(d):
        v=S[a+(2,)]
        if v>0:a+=(0,);vpos+=v
        else:a+=(1,);vneg+=v
    vals=[]
    for o in ORDERS:
        W=perm_of_packets(D,o)
        z=W.index(D[a][0])
        vals.append(sum(k*u[i]-p for i in W[:z]))
    A,B,C=vals
    assert C-B==vpos and B-A==vneg
    assert max(map(abs,vals))>=k*c*d/4
    return max(map(abs,vals))

def boundary_orders(D,k,repeat=False):
    p=k//2
    P=[perm_of_packets(D,o) for o in ORDERS]
    if repeat:P.append(P[-1])
    out=[]
    for L,R in zip(P[::2],P[1::2]):
        blocks=[[(e,j) for j in range(p)] for e in L]
        blocks += [[(e,j) for j in range(p,k)] for e in reversed(R)]
        out.append(blocks)
    return out

def lower_controls():
    R=random.Random(4181);res=[]
    for k,d,mode in [(2,1,"residues"),(2,2,"residues"),(3,2,"residues"),
                     (5,3,"residues"),(7,2,"residues"),(17,3,"residues"),
                     (19,2,"single"),(57,3,"single"),(163,4,"single")]:
        D,n=packets_of_tree(d,k,mode)
        P=[perm_of_packets(D,o) for o in ORDERS];P.append(P[-1])
        OO=boundary_orders(D,k,True)
        wanted=0
        pat=product(range(2),repeat=n) if n<=12 else (tuple(R.randrange(2) for _ in range(n)) for t in range(32))
        for u in pat:
            lower_certificate(D,u,k,d,mode);wanted+=1
            x=[];y=[]
            for v in P:
                running=0
                for i in v:running+=k*u[i]-k//2;x.append(running)
            for O in OO:
                z=0
                for A in O:
                    selected=0 if u[A[0][0]] else k-1
                    z+=k*int((A[0][0],selected) in A)-len(A)
                    y.append(z)
                assert z==0
            assert set(x)|{0}==set(y)|{0}
        res.append((k,d,n,mode,wanted))
    return res

def two_matroid_linear(n):
    U=set(range(2*n))
    L=[{2*i,2*i+1} for i in range(n)]
    R=[{(2*i+1)%(2*n),(2*i+2)%(2*n)} for i in range(n)]
    common=[]
    for z in product(range(2),repeat=n):
        A={2*i+a for i,a in enumerate(z)}
        if all(len(A&T)==1 for T in R):common.append(A)
    assert len(common)==2 and common[0]==U-common[1]
    assert max(abs(2*len(A&set(range(0,2*n,2)))-n) for A in common)==n
    return Q(n,2)

if __name__=="__main__":
    print("ternary endpoint replay",lower_controls())
    print("upper exact-rational replay",upper_controls())
    print("two partitions, single-prefix linear contrast",two_matroid_linear(12))
