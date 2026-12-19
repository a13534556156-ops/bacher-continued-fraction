#!/usr/bin/env python3
"""Author replay #463. Decimal finite-temperature solve; standard library only."""
from decimal import Decimal as D, getcontext
from itertools import combinations
getcontext().prec=83
ZERO,ONE,TWO=D(0),D(1),D(2)


def gauss(a,b):
    A=[list(row)+[v] for row,v in zip(a,b)]
    n=len(A)
    for k in range(n):
        j=max(range(k,n),key=lambda j: abs(A[j][k]))
        A[k],A[j]=A[j],A[k]
        u=A[k][k]
        assert u!=0
        for i in range(k+1,n):
            v=A[i][k]/u
            for s in range(k+1,n+1):
                A[i][s]-=v*A[k][s]
    sol=[ZERO]*n
    for k in range(n-1,-1,-1):
        sol[k]=(A[k][-1]-sum(A[k][j]*sol[j] for j in range(k+1,n)))/A[k][k]
    return sol


def plan_at(C,L,a,b,T,old=None):
    n=len(b)
    factors=[[L[i][j]*(-C[i][j]/T).exp() for j in range(n)] for i in range(len(a))]
    z=[ZERO]*n if old is None else old.copy()
    def data(z):
        V=[v.exp() for v in z]
        Q=[[m*v for m,v in zip(row,V)] for row in factors]
        s=[sum(row) for row in Q]
        value=sum(w*t.ln() for w,t in zip(a,s))-sum(w*v for w,v in zip(b,z))
        X=[[v*w/t for v in row] for row,w,t in zip(Q,a,s)]
        return value,X
    for iterations in range(160):
        value,X=data(z)
        c=[sum(row[j] for row in X) for j in range(n)]
        jac=[[(c[j] if j==k else ZERO)-sum(row[j]*row[k]/w for row,w in zip(X,a))
              for k in range(n-1)] for j in range(n-1)]
        delta=gauss(jac,[b[j]-c[j] for j in range(n-1)])+[ZERO]
        if max(map(abs,delta))<D('1e-45'):
            assert max(abs(x-y) for x,y in zip(c,b))<D('1e-43')
            return X,z,iterations
        s=ONE
        for _ in range(130):
            y=[u+s*v for u,v in zip(z,delta)]
            nv,_=data(y)
            if nv<=value:
                z=y
                break
            s/=2
        else:
            raise AssertionError("no descent")
    raise AssertionError("Newton iterations")


def eig_sym(A):
    A=[r.copy() for r in A]
    n=len(A)
    for _ in range(2000):
        i,j=max(combinations(range(n),2),key=lambda ij:abs(A[ij[0]][ij[1]]))
        x=A[i][j]
        if abs(x)<D('1e-67'):
            return sorted(A[k][k] for k in range(n))
        tau=(A[j][j]-A[i][i])/(2*x)
        t=(ONE if tau>=0 else -ONE)/(abs(tau)+(1+tau*tau).sqrt())
        c=ONE/(1+t*t).sqrt()
        s=c*t
        A[i][i]-=t*x
        A[j][j]+=t*x
        A[i][j]=A[j][i]=ZERO
        for k in range(n):
            if k in (i,j):
                continue
            u,v=A[k][i],A[k][j]
            A[k][i]=A[i][k]=c*u-s*v
            A[k][j]=A[j][k]=s*u+c*v
    raise AssertionError("Jacobi iterations")


def gap_spectrum(X,a,b):
    B=[w.sqrt() for w in b]
    L=[[(ONE if j==k else ZERO)-
        sum(row[j]*row[k]/w for row,w in zip(X,a))/(B[j]*B[k])
        for k in range(len(b))] for j in range(len(b))]
    v=eig_sym(L)
    assert abs(v[0])<D('1e-42')
    return v[1:]


def cert(c,R,S,s):
    q=len(s)
    E=[(R[i],S[j],C-s[R[i]]+s[S[j]]) for i,row in enumerate(c)
       for j,C in enumerate(row) if R[i]!=S[j]]
    n=0
    for mask in range(1,(1<<q)-1):
        a,b=[[],[]]
        for i,j,w in E:
            if ((mask>>i)&1) and not ((mask>>j)&1):a.append(w)
            if ((mask>>j)&1) and not ((mask>>i)&1):b.append(w)
        assert min(a)==min(b)>0
        n+=1
    return n


def run(c,soft,R,S,a,b,s,pref,gaps,temperatures,tol,max_off=None):
    c=[[D(x) for x in row] for row in c]
    soft=[[D(x) for x in row] for row in soft]
    a,b=list(map(D,a)),list(map(D,b))
    z=None
    ellcnt=0
    errors=[]
    for temp in temperatures:
        T=D(temp)
        X,z,it=plan_at(c,soft,a,b,T,z)
        v=gap_spectrum(X,a,b)
        final=[v[j]*(D(l)/T).exp() for j,(l,_) in enumerate(gaps)]
        ellcnt+=len(final)
        assert all(v>0 and v/k<3 for v,(_,k) in zip(final,gaps)), final
        errors.append(max(abs(v/k-1) for v,(_,k) in zip(final,gaps)))
    assert errors[-1] < errors[-2] < errors[-3], errors
    assert max(abs(r/k-1) for r,(_,k) in zip(final,gaps))<D(tol), final
    ferr=ZERO
    for (i,j),w in pref.items():
        r=c[i][j]-s[R[i]]+s[S[j]]
        x=X[i][j]*(r/T).exp()
        ferr=max(ferr,abs(x/w-1))
    assert ferr<D(tol), ferr
    if max_off is not None:
        exponent,expected=max_off
        surplus=sum(c[i][j]*x for i,row in enumerate(X) for j,x in enumerate(row))
        assert abs(surplus*(D(exponent)/T).exp()/expected-1)<D(tol)
    return cert(c,R,S,s),ellcnt,len(pref),[float(x) for x in final],float(ferr)


def square(K):
    c=[[0,0,1,K],[0,0,1,K],[1,3,0,K+1],[K+1,K+1,K,0]]
    a=[1]*4
    G=[0,0,1,2]
    pr={(0,2):D('.5'),(1,2):D('.5'),(2,0):D(1),(2,1):D(1),
        (0,3):D('.5'),(1,3):D('.5'),(3,0):D(1),(3,1):D(1),
        (3,2):D(1),(2,3):D(1)}
    return run(c,[[1]*4 for _ in a],G,G,a,a,[0,0,0],pr,[(K,D(8)/3),(1,D(3))],
               ['1.1','.63','.4','.27','.20','.14'],'.015',(1,D(2)))


def rectangle(softcase):
    K=6
    c=[[0,1,K+2,K+2,K],[0,K+2,1,K+2,K+2],[1,0,0,0,K+2],[K+2,K+2,K,K+2,0]]
    L=[[1]*5 for _ in range(4)]
    if softcase:
        L[0][1],L[1][2],L[2][0],L[0][4],L[3][2]=D(2),D('.5'),D(3),D(2),D('.5')
    M,N,U,V=D(L[0][1])+4*D(L[1][2]),D(L[2][0]),D(L[0][4]),2*D(L[3][2])
    ratio=(N/M).sqrt()
    scale=(V/(U*ratio)).sqrt()
    pr={(0,1):D(L[0][1])*ratio,(1,2):4*D(L[1][2])*ratio,(2,0):N/ratio,
        (0,4):U*ratio*scale,(3,2):V/scale}
    fast=2*(M*N).sqrt()*(ONE/3+ONE/4)
    slow=2*(U*ratio*V).sqrt()*(ONE/7+ONE)
    return run(c,L,[0,0,1,2],[0,1,1,1,2],[1,2,4,1],[3,1,2,1,1],[0,0,0],pr,
               [(K,slow),(1,fast)],['1.3','.73','.45','.3','.20','.14'],'.017')


def asymmetric_triangle():
    c=[[0,1,11],[10,0,2],[3,9,0]]
    return run(c,[[1]*3 for _ in c],list(range(3)),list(range(3)),[1]*3,[1]*3,[-1,0,0],
               {(i,j):D(1) for i in range(3) for j in range(3) if i!=j},[(2,D(3)),(2,D(3))],
               ['1.5','.9','.61','.42','.28','.19'],'.01')


def main():
    out=[]
    for K in (4,6,9):
        out.append(square(K));print("square barrier",K,"scaled gaps",out[-1][3])
    for s in (False,True):
        out.append(rectangle(s));print("rectangular, soft weights",s,"scaled gaps",out[-1][3])
    out.append(asymmetric_triangle());print("directed triangle shifted levels",out[-1][3])
    print("exact directed cut checks:",sum(x[0] for x in out))
    print("scaled spectral check values:",sum(x[1] for x in out))
    print("entry prefactors tested at the final temperature:",sum(x[2] for x in out))
    print("largest final relative prefactor discrepancy:",max(x[4] for x in out))
    print("OK: author replay. Numerical solves check but do not prove the formulas.")


if __name__=="__main__":
    main()
