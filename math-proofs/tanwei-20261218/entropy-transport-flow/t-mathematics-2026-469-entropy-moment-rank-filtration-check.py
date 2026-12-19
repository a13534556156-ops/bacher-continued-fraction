#!/usr/bin/env python3
"""Author replay #469: exact small lexicographic faces, Decimal moment equations."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations
getcontext().prec=100
Z,O=D(0),D(1)
le=(F(0),F(0))


def dec(v):
    return D(v.numerator)/D(v.denominator) if isinstance(v,F) else D(v)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def ad(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sb(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(a,t):
    return tuple(x*t for x in a)


def vecsum(ss,n):
    t=(F(0),)*n
    for v in ss:
        t=ad(t,v)
    return t


def rref(rows,n):
    R=[list(map(F,r)) for r in rows]
    q=0
    pivot=[]
    for j in range(n):
        ind=next((k for k in range(q,len(R)) if R[k][j]),None)
        if ind is None:
            continue
        R[q],R[ind]=R[ind],R[q]
        v=R[q][j]
        R[q]=[a/v for a in R[q]]
        for i in range(len(R)):
            if i!=q and R[i][j]:
                f=R[i][j]
                R[i]=[a-f*b for a,b in zip(R[i],R[q])]
        q+=1
        pivot.append(j)
    return R,pivot


def solve(rows,b,n):
    R,p=rref([list(r)+[z] for r,z in zip(rows,b)],n)
    if any(not any(row[:n]) and row[n] for row in R):
        return None
    out=[F(0)]*n
    for i,j in enumerate(p):
        out[j]=R[i][n]
    return out


def null(rows,n):
    R,p=rref(rows,n)
    ans=[]
    for j in range(n):
        if j in p:
            continue
        v=[F(0)]*n
        v[j]=F(1)
        for i,k in enumerate(p):
            v[k]=-R[i][j]
        ans.append(v)
    return ans


def basis(cols,d):
    out=[]
    rank=0
    for v in cols:
        new=len(rref(out+[v],d)[1])
        if new>rank:
            out.append(v)
            rank=new
    return out


def vertices(cols,b):
    n=len(cols);d=len(b)
    rank=len(basis(cols,d))
    assert rank<=d
    for support in combinations(range(n),rank):
        if rank and len(basis([cols[j] for j in support],d))<rank:
            continue
        rows=[[cols[j][k] for j in support] for k in range(d)]
        x=solve(rows,b,rank)
        if x is not None and all(v>=0 for v in x):
            out=[F(0)]*n
            for j,v in zip(support,x):
                out[j]=v
            yield out


def rays(cols,d):
    return list(vertices([tuple(v)+(F(1),) for v in cols],[F(0)]*d+[F(1)]))


def feasible(ineq,d):
    # Exact Fourier-Motzkin, only for the tiny certificates here.
    if d==0:
        assert all(c>=0 for _,c in ineq)
        return []
    U=[(a,b) for a,b in ineq if a[-1]>0]
    L=[(a,b) for a,b in ineq if a[-1]<0]
    reduced=[(a[:-1],b) for a,b in ineq if a[-1]==0]
    reduced += [(sb(mul(a[:-1],1/a[-1]),mul(c[:-1],1/c[-1])),b/a[-1]-f/c[-1])
                for a,b in U for c,f in L]
    x=feasible(reduced,d-1)
    up=min(((v-dot(a[:-1],x))/a[-1] for a,v in U),default=None)
    lo=max(((v-dot(a[:-1],x))/a[-1] for a,v in L),default=None)
    assert up is None or lo is None or lo<=up
    y=(lo+up)/2 if lo is not None and up is not None else (
       lo+1 if lo is not None else up-1 if up is not None else F(0))
    return x+[y]


def face(cols,g,b):
    d=len(b);ms=list(vertices(cols,b));rr=rays(cols,d)
    assert ms
    obj=lambda y:vecsum((mul(v,w) for v,w in zip(g,y)),2)
    best=min(map(obj,ms))
    opt=[x for x in ms if obj(x)==best]+[x for x in rr if obj(x)==le]
    assert all(obj(x)>=le for x in rr)
    E=[j for j in range(len(cols)) if any(x[j] for x in opt)]
    p=[solve([cols[j] for j in E],[g[j][k] for j in E],d) for k in range(2)]
    N=null([cols[j] for j in E],d)
    J=[j for j in range(len(cols)) if j not in E]
    u=[tuple(dot(v,cols[j]) for v in N) for j in J]
    b=[sb(g[j],tuple(dot(v,cols[j]) for v in p)) for j in J]
    rr=rays(u,len(N))
    pos=[vecsum((mul(v,w) for v,w in zip(b,x)),2) for x in rr]
    nu=min(pos) if pos else (F(0),F(1))
    assert nu>le
    b=[sb(v,mul(nu,F(1,2))) for v in b]
    remaining=list(range(len(J)))
    for k in range(2):
        psi=feasible([(u[i],b[i][k]) for i in remaining],len(N))
        p[k]=ad(p[k],vecsum((mul(a,v) for a,v in zip(N,psi)),d))
        remaining=[i for i in remaining if dot(u[i],psi)==b[i][k]]
    for j,v in enumerate(cols):
        sl=sb(g[j],tuple(dot(w,v) for w in p))
        assert (sl==le)==(j in E) and sl>=le
    return E,p


def dec_gauss(M,b):
    n=len(b)
    a=[list(r)+[x] for r,x in zip(M,b)]
    for k in range(n):
        j=max(range(k,n),key=lambda i:abs(a[i][k]))
        a[k],a[j]=a[j],a[k]
        assert a[k][k]
        for i in range(k+1,n):
            q=a[i][k]/a[k][k]
            for j in range(k+1,n+1): a[i][j]-=q*a[k][j]
    x=[Z]*n
    for k in range(n-1,-1,-1):
        x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,n)))/a[k][k]
    return x


def moment(cols,w,b,x=None):
    n=len(b);M=[list(map(dec,v)) for v in cols]
    x=[Z]*n if x is None else list(x)
    for _ in range(600):
        f=[a*dot(v,x).exp() for v,a in zip(M,w)]
        g=[sum(v[j]*a for v,a in zip(M,f))-b[j] for j in range(n)]
        H=[[sum(a*v[j]*v[k] for a,v in zip(f,M)) for k in range(n)] for j in range(n)]
        step=dec_gauss(H,[-v for v in g])
        large=max(map(abs,step))
        if large<D('1e-41'):
            return x,f
        t=min(O,O/large)
        x=[v+t*u for v,u in zip(x,step)]
    raise AssertionError("Newton did not converge")


def exact_layers(A,c,w,B):
    n=len(A[0]);sel=[]; z=[Z]*n
    s=[(F(0),)*n for _ in range(2)]
    hist=[]
    while len(sel)<n:
        Q=null(sel,n)
        y=[tuple(dot(v,a) for v in Q) for a in A]
        js=[i for i,v in enumerate(y) if any(v)]
        AA=[y[j] for j in js]
        cc=[sb(c[j],tuple(dot(r,A[j]) for r in s)) for j in js]
        rr=rays(AA,len(Q))
        lam=min((vecsum((mul(v,w) for v,w in zip(cc,y0)),2) for y0 in rr),default=None)
        h=None
        for r,b in sorted(B.items()):
            v=[dot(q,b) for q in Q]
            if any(v):
                h=r
                break
        l=h if lam is None else lam if h is None else min(h,lam)
        assert l is not None
        if h!=l:
            v=[F(0)]*len(Q)
        E,p=face(AA,[sb(r,l) for r in cc],v)
        for t in range(2):
            s[t]=ad(s[t],vecsum((mul(q,u) for q,u in zip(Q,p[t])),n))
        ps=[AA[j] for j in E]
        V=basis(ps,len(Q))
        ff=[tuple(dot(v,a) for v in V) for a in ps]
        ww=[w[js[j]]*dot(list(map(dec,A[js[j]])),z).exp() for j in E]
        th,_=moment(ff,ww,[dec(dot(x,v)) for x in V])
        for t,v1 in zip(th,V):
            u=vecsum((mul(q,f) for q,f in zip(Q,v1)),n)
            z=[j+t*dec(f) for j,f in zip(z,u)]
        sel=basis(sel+[A[js[j]] for j in E],n)
        hist.append(l)
    return [sb(v,tuple(dot(p,a) for p in s)) for a,v in zip(A,c)],[
        t*dot(list(map(dec,a)),z).exp() for a,t in zip(A,w)],hist


def spec2(A,f):
    a=sum(dec(v[0])**2*y for v,y in zip(A,f)); b=sum(dec(v[0]*v[1])*y for v,y in zip(A,f))
    d=sum(dec(v[1])**2*y for v,y in zip(A,f))
    hi=(a+d+((a-d)**2+4*b*b).sqrt())/2
    return hi,(a*d-b*b)/hi


def sx(v,L):
    return (-sum(dec(a)*b for a,b in zip(v,L))).exp()


def case(name,A,c,w,B,expected,lt=None):
    A=[tuple(map(F,v)) for v in A]
    c=[tuple(map(F,v)) for v in c]
    w=list(map(D,w))
    B={tuple(map(F,h)):tuple(map(F,b)) for h,b in B.items()}
    r,k,his=exact_layers(A,c,w,B)
    assert r==[tuple(map(F,v)) for v in expected],(name,r)
    err=[]
    x=None
    count=0
    for e in map(D,('.55','.36','.24','.16','.11','.075','.053','.038')):
        L=(1/e,(1/e).ln())
        b=[sum(sx(h,L)*dec(v[i]) for h,v in B.items()) for i in range(len(A[0]))]
        x,X=moment(A,[v*sx(a,L) for v,a in zip(w,c)],b,x)
        yf=[v*sx(a,L) for v,a in zip(k,r)]
        err.append(max(abs(u/v-1) for u,v in zip(X,yf)))
        count+=len(X)
        if lt is not None:
            pred=lt(A,r,k,L)
            now=spec2(A,X)
            assert max(abs(u/v-1) for u,v in zip(now,pred))<D('.8')
    assert err[-1]<D('.03') and err[-1]<err[0]/5,(name,err,r,k)
    print(name,"layers",[tuple(str(v) for v in h) for h in his],
          "last mass error",f"{err[-1]:.3E}")
    if lt is not None:
        assert max(abs(u/v-1) for u,v in zip(now,pred))<D('.035'),(now,pred)
    return count,k


def leadmom(A,r,k,L):
    return 5*sx(r[2],L), (k[0]+4*k[1])/5*sx(min(r[0],r[1]),L) if r[0]==r[1] else (
            (k[0]/5*sx(r[0],L)) if r[0]<r[1] else (4*k[1]/5*sx(r[1],L)))


def main():
    A=[(1,0),(0,1),(2,1)]
    C=[(2,0),(3,0),(1,0)]
    w=[1]*3
    T=F(7,3)
    cases=[]
    cases.append(case("normal cone / exact stoichiometric demand",A,C,w,{(1,0):(2,1)},
                      [(T,0),(T,0),(1,0)],leadmom))
    cases.append(case("critical signed transverse moment",A,C,w,{(1,0):(2,1),(T,0):(1,0)},
                      [(T,0),(T,0),(1,0)],leadmom))
    cases.append(case("early transverse demand above line",A,C,w,{(1,0):(2,1),(2,0):(2,0)},
                      [(2,0),(3,0),(1,0)],leadmom))
    cases.append(case("early transverse demand below line",A,C,w,{(1,0):(2,1),(2,0):(-2,0)},
                      [(F(5,2),0),(2,0),(1,0)],leadmom))
    assert abs(cases[0][1][0]-2*cases[0][1][1])<D('1e-36')
    u=cases[1][1][0]
    assert abs(u-2/u**2-1)<D('1e-36')
    J=[(1,0,0),(1,1,0),(1,0,1),(1,2,1)]
    cases.append(case("normalized four-atom moment model",J,[(0,0)]+C,[1]*4,
                      {(0,0):(1,0,0),(1,0):(0,2,1),(2,0):(0,2,0)},
                      [(0,0),(2,0),(3,0),(1,0)]))
    cases.append(case("non-graphic signed spanning configuration",
                      [(2,0),(-1,0),(1,1),(0,-1)],
                      [(1,0),(1,0),(4,0),(5,0)],[1]*4,
                      {(2,0):(0,1)},[(1,0),(1,0),(2,0),(7,0)]))
    cases.append(case("same exponential scale, early polynomial demand",A,C,w,
                      {(1,0):(2,1),(T,-2):(2,0)},[(T,-2),(T,4),(1,0)],leadmom))
    print("numerical per-coordinate leading mass comparisons:",sum(c[0] for c in cases))
    print("numerical 2-mode Hessian spectrum comparisons:",5*8)
    print("OK: author replay only, not a formal or independent proof check.")


if __name__=="__main__":
    main()
