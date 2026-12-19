#!/usr/bin/env python3
"""Author replay #465. Independent Decimal semidual checks, standard library only."""
from decimal import Decimal as D, getcontext
from itertools import combinations
getcontext().prec=136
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



def dsch(x):
    return D(x)


def sh(x):
    return (x.exp()-(-x).exp())/2


def ch(x):
    return (x.exp()+(-x).exp())/2


def close_ratio(a,b,tol):
    return abs(a/b-1)<D(tol)


def pair_case(h,t):
    h,t=D(h),D(t)
    c=[[D(0),D(1)],[D(5),D(0)]]
    L=[[ONE,ONE],[ONE,ONE]]
    prev=None
    err=[]
    out=[]
    for temp in ('1','.62','.38','.21','.12','.075','.05'):
        T=D(temp)
        net=t*(-h/T).exp()
        a=[ONE+net/2,ONE-net/2]
        b=[a[1],a[0]]
        X,prev,_=plan_at(c,L,a,b,T,prev)
        eps=(-D(3)/T).exp()
        u,v=X[0][1],X[1][0]
        assert abs(u-v-net)<D('1e-43')
        plus=((net*net+4*eps*eps).sqrt()+abs(net))/2
        minus=eps*eps/plus
        if t<0:
            plus,minus=minus,plus
        spec=gap_spectrum(X,a,b)[0]
        target=(1/b[0]+1/b[1])*(plus+minus)
        err.append(max(abs(u/plus-1),abs(v/minus-1),abs(spec/target-1)))
        assert abs(u*v/(eps*eps*X[0][0]*X[1][1])-1)<D('1e-115')
        out=[float(u/eps),float(v/eps),float(spec/(plus+minus))]
    assert err[-1]<D('3e-5') and err[-1]<err[0]/10
    return len(err),out


def three_case(h,t):
    h,t=D(h),D(t)
    c=[[D(0),D(2),D(3)],[D(2),D(0),D(2)],[D(3),D(2),D(0)]]
    L=[[ONE]*3 for _ in c]
    prev=None
    last_errors=[]
    for temp in ('1','.59','.33','.20','.12','.075','.055','.043'):
        T=D(temp)
        net=t*(-h/T).exp()
        a=[ONE+net/2,ONE,ONE-net/2]
        b=list(reversed(a))
        X,prev,_=plan_at(c,L,a,b,T,prev)
        u,v=(-D(2)/T).exp(),(-D(3)/T).exp()
        lo,hi=ZERO,D(160)
        for _ in range(490):
            mid=(lo+hi)/2
            if 2*u*sh(mid)+2*v*sh(2*mid)<net:
                lo=mid
            else:
                hi=mid
        y=(lo+hi)/2
        F={(0,1):u*y.exp(),(1,0):u*(-y).exp(),
           (1,2):u*y.exp(),(2,1):u*(-y).exp(),
           (0,2):v*(2*y).exp(),(2,0):v*(-2*y).exp()}
        A,B=2*u*ch(y),2*v*ch(2*y)
        pred=sorted([A+2*B,3*A])
        spec=gap_spectrum(X,a,b)
        last_errors.append(max([abs(X[i][j]/x-1) for (i,j),x in F.items()]
                                +[abs(x/y-1) for x,y in zip(spec,pred)]))
    assert last_errors[-1]<D('1e-4') and last_errors[-1]<last_errors[0]/8, last_errors
    if h==1:
        s=((1+4*t).sqrt()-1)/2
        terms=[s+2*s*s,3*s]
        w=(-D(1)/T).exp()
        assert close_ratio(A/w,s,'2e-8') and close_ratio(B/w,s*s,'2e-8')
        assert all(close_ratio(x/w,y,'2e-7') for x,y in zip(spec,sorted(terms)))
        # Verify the two labelled mode Rayleigh factors, not just the sorted eigenvalues.
        for f,tar in (([1,0,-1],terms[0]),([1,-2,1],terms[1])):
            energy=sum(sum(row[j]*row[k]*(f[j]-f[k])**2 for j in range(3) for k in range(j+1,3))/ai
                       for row,ai in zip(X,a))
            mu=sum(vv*bb for vv,bb in zip(f,b))/sum(b)
            var=sum(bb*(vv-mu)**2 for vv,bb in zip(f,b))
            assert close_ratio(energy/var/w,tar,'2e-7')
    return len(last_errors),[float(x/y) for x,y in zip(spec,pred)]


def quotient(G,delta):
    q=len(delta)
    # Asymmetric balance with prescribed demand, independent solver for the reduced problem.
    z=[ZERO]*q
    for it in range(220):
        F=[[G[i][j]*(z[i]-z[j]).exp() if i!=j else ZERO for j in range(q)]
           for i in range(q)]
        g=[sum(F[i])-sum(F[j][i] for j in range(q))-delta[i] for i in range(q)]
        W=[[F[i][j]+F[j][i] for j in range(q)] for i in range(q)]
        H=[[(sum(W[i]) if i==j else -W[i][j]) for j in range(q-1)]
           for i in range(q-1)]
        step=gauss(H,[-x for x in g[:-1]])+[ZERO]
        v=max(map(abs,step))
        if v<D('1e-48'):
            return F
        coef=min(ONE,ONE/v)
        z=[a+coef*b for a,b in zip(z,step)]
    raise AssertionError("quotient solve")


def rectangle(h):
    K=6
    c=[[0,1,K+2,K+2,K],[0,K+2,1,K+2,K+2],[1,0,0,0,K+2],[K+2,K+2,K,K+2,0]]
    c=[[D(x) for x in row] for row in c]
    L=[[ONE]*5 for _ in c]
    L[0][1],L[1][2],L[2][0],L[0][4],L[3][2]=D(2),D('.5'),D(3),D(2),D('.5')
    M=[ONE,TWO,ONE,ONE];N=[ONE,ONE,TWO,ONE,ONE] # limiting support factors
    R,S=[0,0,1,2],[0,1,1,1,2]
    z=None
    err=[]
    for temp in ('1.3','.75','.43','.24','.14','.09','.06','.037'):
        T=D(temp)
        net=(-D(h)/T).exp()
        a=[ONE+T*T/10,TWO-T*T/10+net,D(4),ONE-net]
        b=[D(3),ONE+T**3/8,TWO-T**3/8,ONE,ONE]
        X,z,_=plan_at(c,L,a,b,T,z)
        delta=[net,ZERO,-net]
        G=[[sum(M[i]*N[j]*L[i][j]*(-c[i][j]/T).exp()
                for i in range(4) for j in range(5) if R[i]==u and S[j]==v)
             if u!=v else ZERO for v in range(3)] for u in range(3)]
        F=quotient(G,delta)
        masses=[sum(b[j] for j in range(5) if S[j]==u) for u in range(3)]
        w=[[F[u][v]+F[v][u] for v in range(3)] for u in range(3)]
        Lq=[[(sum(w[u])/masses[u] if u==v else -w[u][v]/(masses[u]*masses[v]).sqrt())
             for v in range(3)] for u in range(3)]
        predicted=eig_sym(Lq)[1:]
        observed=gap_spectrum(X,a,b)
        assert observed[2]>D('.2') # separation of fast microscopic mode
        edge_pred=[M[i]*N[j]*L[i][j]*(-c[i][j]/T).exp()*F[R[i]][S[j]]/G[R[i]][S[j]]
                   for i in range(4) for j in range(5) if R[i]!=S[j]]
        edge_obs=[X[i][j] for i in range(4) for j in range(5) if R[i]!=S[j]]
        err.append(max([abs(x/y-1) for x,y in zip(edge_obs,edge_pred)]
                       +[abs(x/y-1) for x,y in zip(observed,predicted)]))
    assert err[-1]<D('.0004') and err[-1]<err[0]/10,err
    return len(err),float(err[-1])


def main():
    count=0
    for h,t in ((1,1),(3,.5),(3,-2),(5,1)):
        n,out=pair_case(h,str(t))
        count+=n
        print("two-block h,t / final normalized flows and gap factor:",h,t,out)
    print("two-block temperature checks:",count)
    count=0
    for h,t in (('.55','1'),('1','.4'),('1','2'),('1','4'),('1.4','1'),('2','1'),('2.6','1')):
        n,out=three_case(h,t)
        count+=n
        print("three-block h,t / observed:predicted gap ratios:",h,t,out)
    print("three-block temperature checks:",count)
    count=0
    for h in (2,6,9):
        n,e=rectangle(h)
        count+=n
        print("4x5 rectangular h / final max relative discrepancy:",h,e)
    print("rectangular temperature checks:",count)
    print("OK: author replay, not a formal or independent verification.")


if __name__=="__main__":
    main()
