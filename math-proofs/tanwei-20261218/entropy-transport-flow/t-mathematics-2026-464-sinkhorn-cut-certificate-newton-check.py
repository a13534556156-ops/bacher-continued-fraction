#!/usr/bin/env python3
"""Author replay for #464. All finite solves use the Python Decimal standard library."""
from decimal import Decimal as D, getcontext
from itertools import product
getcontext().prec=184
Z,O=D(0),D(1)


def gap(z):
    return max(z)-min(z)


def diff(a,b):
    return [u-v for u,v in zip(a,b)]


def normalized(K,a,z):
    ss=[v.exp() for v in z]
    out=[]
    for row,u in zip(K,a):
        q=[m*v for m,v in zip(row,ss)]
        s=sum(q)
        out.append([u*v/s for v in q])
    return out


def marg(X):
    return [sum(x[j] for x in X) for j in range(len(X[0]))]


def conductance(X,a):
    n=len(X[0])
    return [[sum(row[j]*row[k]/w for row,w in zip(X,a)) if j!=k else Z
             for k in range(n)] for j in range(n)]


def imbalance(g,W):
    n=len(g)
    vals=[]
    for mask in range(1,1<<(n-1)):
        inside=[i for i in range(n) if (mask>>i)&1]
        outside=[i for i in range(n) if not (mask>>i)&1]
        den=sum(W[j][k] for j in inside for k in outside)
        assert den>0
        vals.append(abs(sum(g[j] for j in inside))/den)
    return max(vals),len(vals)


def solve(A,y):
    n=len(y)
    a=[list(row)+[u] for row,u in zip(A,y)]
    for k in range(n):
        q=max(range(k,n),key=lambda q:abs(a[q][k]))
        a[k],a[q]=a[q],a[k]
        assert a[k][k]!=0
        for i in range(k+1,n):
            u=a[i][k]/a[k][k]
            for j in range(k+1,n+1):
                a[i][j]-=u*a[k][j]
    t=[Z]*n
    for k in range(n-1,-1,-1):
        t[k]=(a[k][-1]-sum(a[k][j]*t[j] for j in range(k+1,n)))/a[k][k]
    return t


def newton(K,a,b,z,approx=False):
    X=normalized(K,a,z)
    g=diff(marg(X),b)
    W=conductance(X,a)
    N=len(g)
    L=[[(sum(W[j]) if j==k else -W[j][k]) for k in range(N-1)] for j in range(N-1)]
    q=solve(L,g[:-1])+[Z]
    if approx:
        # Deliberately inject a controlled Laplacian residual, not a round-off claim.
        eta,_=imbalance(g,W)
        e=[(eta*eta/4)*D(j%2) for j in range(N)]
        q=[x+y for x,y in zip(q,e)]
    return diff(z,q),g,W


def B(r):
    return ((2*r).exp()-1)/(2*r)-1 if r else Z


def dense_checks():
    ntests,ncuts=0,0
    for m,n,rc in ((3,4,1),(5,5,2),(2,6,3)):
        a=[D(i+1) for i in range(m)]
        K=[[D(1+((i+2)*(j+3)+rc*i*i+2*j*j)%17) for j in range(n)] for i in range(m)]
        b=marg(normalized(K,a,[Z]*n))
        for h,mode in product(('.012','.024','.048','.096','.19'),(0,1,2)):
            z=[D(h)*D((2*j+mode*j*j+1)%n)/D(n) for j in range(n)]
            r=gap(z)
            zp,g,W=newton(K,a,b,z)
            eta,count=imbalance(g,W)
            assert eta<1 and eta<=r.exp()-1+D('1e-105')
            assert r <= -(n-1)*(1-eta).ln()+D('1e-105')
            assert gap(zp)<=(n-1)*r*B(r)+D('1e-105')
            za,_,_=newton(K,a,b,z,approx=True)
            assert gap(za)<=(n-1)*(r*B(r)+eta*eta/4)+D('1e-105')
            ntests+=1
            ncuts+=count
    print("dense cut certificate / exact+inexact Newton:",ntests,"inputs;",ncuts,"cuts")


def path_checks():
    ntests=0
    for n in (3,6,12,25):
        a=[O]*(n-1)
        P=[[(D('.25') if j==i else D('.75') if j==i+1 else Z)
            for j in range(n)] for i in range(n-1)]
        b=marg(P)
        for lam in (Z,D('1e-35')):
            K=[[(1-lam)*x+lam*bj/(n-1) for x,bj in zip(row,b)] for row in P]
            for r in map(D,('.04','.02','.01','.005')):
                zigzag=[r*(j%2) for j in range(n)]
                v,g,W=newton(K,a,b,zigzag)
                ratio=gap(v)/((n-1)*r*r/4)
                assert abs(ratio-1)<D('.032'), (n,lam,r,ratio)
                if n<=12:
                    ramp=[r*j/(n-1) for j in range(n)]
                    v2,g2,W2=newton(K,a,b,ramp)
                    eta,_=imbalance(g2,W2)
                    rat=r/((n-1)*eta)
                    assert abs(rat-1)<D('.015'), (n,lam,r,rat)
                ntests+=1
    print("path sharpness, including strictly positive near-path kernels:",ntests)


def cold_case(H,soft=False):
    if not soft:
        c=[[0,0,1,H],[0,0,1,H],[1,3,0,H+1],[H+1,H+1,H,0]]
        L=[[O]*4 for _ in c]
        a=b=[O]*4
        z0=[Z]*4
    else:
        c=[[0,1,H+2,H+2,H],[0,H+2,1,H+2,H+2],[1,0,0,0,H+2],[H+2,H+2,H,H+2,0]]
        L=[[O]*5 for _ in c]
        L[0][1],L[1][2],L[2][0],L[0][4],L[3][2]=D(2),D('.5'),D(3),D(2),D('.5')
        a,b=list(map(D,[1,2,4,1])),list(map(D,[3,1,2,1,1]))
        ratio=(D(3)/4).sqrt()
        shift=(O/(2*ratio)).sqrt().ln()
        z0=[-ratio.ln()-shift,-shift,D(2).ln()-shift,-shift,Z]
    cnt=0
    for temp in ('.36','.26','.20','.16'):
        T=D(temp)
        K=[[w*(-D(x)/T).exp() for x,w in zip(row,ww)] for row,ww in zip(c,L)]
        seq=[z0]
        cuts=[]
        for _ in range(6):
            v,g,W=newton(K,a,b,seq[-1])
            eta,_=imbalance(g,W)
            cuts.append(eta)
            if eta<D('1e-21'):
                break
            seq.append(v)
        assert cuts[0]<D('.16')
        assert cuts[-1]<D('1e-21')
        assert len(cuts)<=6
        ref=seq[-1]
        r=gap(diff(ref,z0))
        assert r <= -(len(b)-1)*(1-cuts[0]).ln()+D('1e-18')
        for j in range(len(seq)-1):
            r0=gap(diff(ref,seq[j]))
            r1=gap(diff(ref,seq[j+1]))
            assert r1 <= (len(b)-1)*r0*B(r0)+D('1e-18')
        assert cuts[0] < D(4)*(-1/T).exp(), (soft, T, cuts[0]/(-1/T).exp())
        cnt+=len(cuts)
    # Polish the reference far below the slow leakage before perturbing it.
    for _ in range(5):
        v,g,W=newton(K,a,b,ref)
        if max(map(abs,g))<(-D(H)/T).exp()*D('1e-26'):
            break
        ref=v
    else:
        raise AssertionError('need a more accurate reference for the block stress')
    # Add a deliberately wrong block offset to the finite-temperature solution.
    stress_cnt=0
    for offset in (D('.22'),D('.4'),D('.65')):
        bad=ref.copy()
        bad[-1]+=offset
        _,g,W=newton(K,a,b,bad)
        eta,_=imbalance(g,W)
        assert max(map(abs,g)) < D(10)*(-D(H)/T).exp(), (H,T,list(map(float,g)))
        assert eta>(O-(-offset).exp())*D('.99999')
        stress_cnt+=1
    print("cold",H,"soft/rectangular",soft,"last-temperature eta path:",
          [f"{x:.3E}" for x in cuts],"bad-block threshold survives tiny raw marginal residual")
    return cnt,stress_cnt


def main():
    dense_checks()
    path_checks()
    cold=[cold_case(h) for h in (4,8,16,24)]+[cold_case(14,True)]
    print("cold cut cert evaluations:",sum(x[0] for x in cold),
          "deliberately bad block stresses:",sum(x[1] for x in cold))
    print("OK: author replay, not independent/formal verification.")


if __name__=="__main__":
    main()
