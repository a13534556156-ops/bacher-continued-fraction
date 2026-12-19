#!/usr/bin/env python3
"""Tanwei #423: exact integer/Fraction verifier. No package or data dependencies."""
from fractions import Fraction as Q
from itertools import permutations
from random import Random

def instance(r,t,kind, q=0):
    # V: zero or unit vector labels; C: ordinary colors with shared alternating
    # color; E: ordinary colors, same quota t; P: E plus full-support device.
    L=2*t
    n=r*L+(t if kind in "EP" else 0)
    last=r+(kind=="C") if kind in "VC" else 2*r
    # Last coordinate is the charged color; -1 means zero vector, only in V.
    mat=[[last]*n for _ in range(n)]
    A=list(range(n))
    B=A[:]
    for j in range(r):
        for i in range(L):
            u=j*L+i
            v=j*L+(i+1)%L
            B[u]=v
            mat[u][u]=j if kind in "VC" else 2*j
            mat[u][v]=(-1 if kind=="V" else r) if kind in "VC" else 2*j+1
    cols=last+1
    target=[t]*cols
    if kind in "VC": target[-1]=0
    if kind=="C": target[r]=r*t
    ys=[]
    if kind=="P":
        assert r==t and q>=3 and 2*r%q==0
        C=2*r//q
        assert q<=C<=t
        for t0 in range(q):
            p=list(range(n))
            for i in range(C):
                row=r*L+i
                col=r*L+(i+t0)%C
                mat[row][col]=t0*C+i
                p[row]=col
            ys.append(p)
        assert len(ys)==q
    return mat,A,B,target,ys

def hist(mat,P,k):
    v=[0]*k
    for i,j in enumerate(P):
        a=mat[i][j]
        if a>=0: v[a]+=1
    return v

def D_inf(vec,target):
    return max(abs(x-y) for x,y in zip(vec,target))

def repaired(r,t,n):
    # Keep t A edges and t-1 B edges in every block, send its omitted row to
    # the omitted column of the next block. Buffer rows use their identity.
    L=2*t
    P=list(range(n))
    for j in range(r):
        for i in range(t,L-1):
            P[j*L+i]+=1
        P[j*L+L-1]=((j+1)%r)*L+t
    assert sorted(P)==list(range(n))
    return P

def orientation(r,t,n, choose):
    P=list(range(n))
    for j in choose:
        for i in range(2*t):
            P[j*2*t+i]=j*2*t+(i+1)%(2*t)
    return P

def certificate(r,t,kind,mat,P):
    n=len(P)
    k=1+max(max(a) for a in mat)
    v=hist(mat,P,k)
    if kind in "VC":
        s=v[-1]
    else:
        h=sum(mat[i][P[i]]!=k-1 for i in range(2*r*t,n))
        s=v[-1]-t+h
    assert s==sum(mat[i][P[i]]==k-1 for i in range(2*r*t))
    assert s==sum(i<2*r*t and mat[u][i]==k-1 for u,i in enumerate(P))
    bad=0
    for j in range(r):
        ii=range(2*t*j,2*t*(j+1))
        w=sum(mat[i][P[i]]==k-1 for i in ii)
        if w: bad+=1
        else:
            i0=j if kind in "VC" else 2*j
            assert all(mat[i][P[i]]==i0 for i in ii) or all(mat[i][P[i]]!=i0 for i in ii)
    assert bad<=s
    return s,v

def exact():
    perms=0
    sizes=[]
    for kind in ("V","C","E"):
        for r,t in ((1,1),(1,2),(1,3),(2,1),(2,2),(3,1),(4,1)):
            mat,A,B,target,_=instance(r,t,kind)
            n=len(A)
            if n>9: continue
            k=len(target)
            a,b=hist(mat,A,k),hist(mat,B,k)
            assert [x+y for x,y in zip(a,b)]==[2*x for x in target]
            exact_inf=n
            exact_one=n*3
            exact_sq=n**3
            for P in permutations(range(n)):
                s,v=certificate(r,t,kind,mat,P)
                ds=[abs(x-y) for x,y in zip(v,target)]
                inf=max(ds)
                exact_inf=min(exact_inf,inf)
                exact_one=min(exact_one,sum(ds))
                exact_sq=min(exact_sq,sum(d*d for d in ds))
                assert inf>=min(r,t)
                if kind=="E":
                    assert sum(ds)>=2*s+2*max(r-s,0)*t
                    assert sum(d*d for d in ds)>=s*s+2*max(r-s,0)*t*t
                perms+=1
            assert exact_inf==min(r,t)
            if kind=="V" and t>=r:
                assert exact_one==r and exact_sq==r*r
            sizes.append((kind,r,t,exact_inf))
    print("exact permutations:",perms,"family cases:",len(sizes))

def explicit():
    count=0
    for r in range(1,15):
        for t in range(1,12):
            for kind in ("V","C","E"):
                mat,A,B,target,_=instance(r,t,kind)
                k=len(target); n=len(A)
                P=orientation(r,t,n,range(r//2)) if t<=r else repaired(r,t,n)
                vec=hist(mat,P,k)
                assert D_inf(vec,target)==min(r,t)
                if kind=="V" and t>r:
                    assert [abs(x-y) for x,y in zip(vec,target)]==[0]*r+[r]
                count+=1
    print("explicit optimum upper witnesses:",count)

def positive():
    rng=Random(423)
    checked=0
    for r,q in ((8,4),(10,4),(12,4),(16,4),(18,6),(24,6),(30,6)):
        t=r; C=2*r//q
        mat,A,B,target,ys=instance(r,t,"P",q)
        n=len(A); k=len(target)
        Y=[{} for _ in range(n)]
        for i in range(r*2*t):
            Y[i][A[i]]=Q(1,2)
            Y[i][B[i]]=Q(1,2)
        for P in ys:
            assert sorted(P)==list(range(n))
            for i in range(r*2*t,n):
                Y[i][P[i]]=Y[i].get(P[i],Q(0))+Q(1,q)
        unit_hist=[0]*k
        for row in mat:
            for a in row: unit_hist[a]+=1
        lam=Q(2*r+1,n)
        assert all(v==2*r+1 for v in unit_hist[:-1]) and lam==Q(1,r)
        eps=1/(q*(Q(r)+Q(1,q)-lam))
        assert 0<eps<1
        X_hist=[eps*Q(v,n) for v in unit_hist]
        for i,row in enumerate(Y):
            for j,v in row.items():
                X_hist[mat[i][j]]+=(1-eps)*v
        assert X_hist==list(map(Q,target))
        assert all(sum(row.values())==1 for row in Y)
        ycols=[Q(0)]*n
        for row in Y:
            for j,v in row.items(): ycols[j]+=v
        assert ycols==[Q(1)]*n
        assert eps/n>Q(1,(q*r+1)*n)
        for _ in range(100):
            P=list(range(n)); rng.shuffle(P)
            s,v=certificate(r,t,"P",mat,P)
            assert D_inf(v,target)>=min(t,r-C)
            checked+=1
        upper=repaired(r,t,n)
        assert D_inf(hist(mat,upper,k),target)<=r
    print("strictly positive equal-quota instances: 7; randomized permutations:",checked)

if __name__=="__main__":
    exact()
    explicit()
    positive()
