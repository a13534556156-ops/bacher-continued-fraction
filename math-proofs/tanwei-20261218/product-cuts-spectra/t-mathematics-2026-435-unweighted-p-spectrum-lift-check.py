#!/usr/bin/env python3
"""Tanwei #435 author replay; Python 3 standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import Counter
from math import lcm, ceil
from random import Random

def complete_factors_even(n):
    for s in range(n-1):
        yield [(s,n-1)]+ [((s+x)%(n-1),(s-x)%(n-1)) for x in range(1,n//2)]

def factors(L,t):
    assert L&(L-1)==0 and t%2==0
    a=[1<<j for j in range(L.bit_length()-1)]
    a+= [j for j in range(1,L) if j not in a]
    for g in a:
        for b in range(t):
            yield [(i*t+j,(i^g)*t+(j+b)%t)
                   for i in range(L) if i<(i^g) for j in range(t)]
    for base in complete_factors_even(t):
        yield [(i*t+u,i*t+v) for i in range(L) for u,v in base]

def elist_edges(D0,B,L,t):
    n=L*t; E=[]; k=[a-sum(B[i]) for i,a in enumerate(D0)]
    tab=list(factors(L,t))
    for i,kk in enumerate(k):
        E.extend((i*n+u,i*n+v) for pair in tab[:kk] for u,v in pair)
    for i,j in combinations(range(len(k)),2):
        E.extend((i*n+u,j*n+(u+s)%n) for s in range(B[i][j]) for u in range(n))
    return E
def certificate(n,D0,B,E):
    assert len({tuple(sorted(e)) for e in E})==len(E)
    rows=[Counter() for i in range(n*len(D0))]
    for v,u in E:
        assert v!=u
        rows[v][u//n]+=1;rows[u][v//n]+=1
    for i,d in enumerate(D0):
        for v in range(i*n,(i+1)*n):
            assert sum(rows[v].values())==d
            assert all(rows[v][j]==B[i][j] for j in range(len(B)) if j!=i)
    return len(E)

def factors_audit():
    r=Random(435)
    nnn=tot=0
    for L,t in product([2,4,8,16],[2,4,8]):
        seen=set(); n=L*t
        tab=list(factors(L,t))
        assert len(tab)==n-1
        for block in tab:
            assert sorted(v for e in block for v in e)==list(range(n))
            cc={tuple(sorted(e)) for e in block}
            assert not cc&seen
            seen.update(cc)
        assert len(seen)==n*(n-1)//2
        tot+=len(seen)
        ell=L.bit_length()-1
        for _ in range(4):
            k=[r.randrange(ell*t,n) for _ in range(3)]
            B=[[0]*3 for _ in range(3)]
            for i,j in combinations(range(3),2):
                B[i][j]=B[j][i]=r.randrange(min(n,5))
            D0=[z+sum(row) for z,row in zip(k,B)]
            E=elist_edges(D0,B,L,t)
            certificate(n,D0,B,E)
            nnn+=1
    return nnn,tot

def param(m,C):
    den=lcm(*(v.denominator for v in list(m)+[a for row in C for a in row]))
    M=[int(den*v) for v in m];c=[[int(den*v) for v in row] for row in C]
    b=[sum(row) for row in c]
    l=1
    while 8*l*max(M)>(1<<l)*min(M):l+=1
    L=1<<l;s=max(2,l)
    B=max(2*Q(a,d) for a,d in zip(b,M))
    K=max(ceil(2*max(b)/Q(min(M))),ceil(8*l/Q(min(M))),(4*B*L*s*s).__floor__()+1)
    D0=[K*v for v in M]
    t=2*((max(D0)+2*L)//(2*L))
    n=L*t
    assert max(D0)<n
    assert all(l*t<=a-z<n and max(cc)<n for a,z,cc in zip(D0,b,c))
    al=Q(t,2*s*s*max(D0))
    assert al>=Q(1,2*L*s*s)>2*B/K
    return den,K,L,t,n

def parameters():
    r=Random(43501)
    rec=[]
    for j in range(200):
        n=r.randrange(2,7)
        m=[Q(r.randrange(1,13),r.randrange(1,11)) for i in range(n)]
        C=[[Q(0)]*n for _ in range(n)]
        for i in range(1,n):
            j=r.randrange(i)
            C[i][j]=C[j][i]=Q(r.randrange(1,13),r.randrange(1,11))
        rec.append(param(m,C))
    M=list(map(Q,[1,1,1,6]))
    C=[[Q(0),Q(2),Q(0),Q(0)],
       [Q(2),Q(0),Q(4),Q(0)],
       [Q(0),Q(4),Q(0),Q(3)],
       [Q(0),Q(0),Q(3),Q(0)]]
    return len(rec),param(M,C)

def asymmetric(k):
    E0=[(u,k+v) for u in range(k) for v in range(k) if u!=v]
    E1=list(combinations(range(2*k,4*k),2))
    EX=[(u,u+2*k) for u in range(2*k)]
    return E0,E1,EX

def signed_real(x,p):
    return (abs(x)**(p-1))*(1 if x>0 else -1) if x else 0

def exact_small_asym():
    k=64;n=2*k
    E0,E1,EX=asymmetric(k);E=E0+E1+EX
    count=certificate(n,[k,2*k],[[0,1],[1,0]],E)
    # Low p=2 quotient eigenpair lifts coordinate by coordinate.
    D0=[k]*n+[2*k]*n
    f=[2]*n+[-1]*n; deltas=Counter()
    for a,b in E:deltas[a]+=f[a]-f[b];deltas[b]+=f[b]-f[a]
    assert all(2*k*deltas[a]==3*D0[a]*f[a] for a in range(2*n))
    r=Random(43502)
    stats=Counter()
    for trial in range(60):
        if trial<20:
            z=[r.randrange(-6,7) for i in D0]
        elif trial<40:
            z=[r.randrange(-1,2) for i in D0]
        else:
            z=[r.randrange(2) for i in D0]
        mu=[Q(sum(z[i*n:(i+1)*n]),n) for i in [0,1]]
        z0=[Q(a)-mu[i//n] for i,a in enumerate(z)]
        a=Q(r.randrange(-8,9),5)
        for p in [1,2]:
            V=sum(d*abs(x)**p for d,x in zip(D0,z0))
            I=sum(abs(z[u]-z[v])**p for u,v in E0+E1)
            X=sum(abs(z[u]-z[v])**p for u,v in EX)
            assert I>=V/10 and X>=n*abs(mu[0]-mu[1])**p
            N=sum(d*abs(y-a)**p for d,y in zip(D0,z))
            N0=sum(d*abs(mu[i//n]-a)**p for i,d in enumerate(D0))
            assert N<=N0+2*V
            dotcross=sum(signed_real(z[u]-z[v],p)*(z0[u]-z0[v]) for u,v in EX)
            dotN=sum(d*signed_real(v-a,p)*q for d,v,q in zip(D0,z,z0))
            assert dotcross>=0 and dotN<=2*V
            stats['exact_p_projection_checks']+=1
    return count,dict(stats)
def p3_break():
    n=20;gg=[1,-1]+[0]*(n-2)
    e1=[(u,v) for base in [0,n] for u,v in combinations(range(base,base+n),2)]
    e2=[(u,u+n) for u in range(n)]
    ratios=[]
    for eta in [Q(1,10),Q(1,50),Q(1,200)]:
        f=[1+eta*z for z in gg]+[-1+eta*z for z in gg]
        assert sorted(f)==sorted(-z for z in f)
        E0=sum(abs(f[u]-f[v])**3 for u,v in e2)
        assert E0==8*n
        E=E0+sum(abs(f[u]-f[v])**3 for u,v in e1)
        W=n*sum(abs(e)**3 for e in f)
        assert E/W<Q(4,n)
        ratios.append((str(eta),str(E/W)))
    return ratios
if __name__=='__main__':
    print("full lifts checked / factored edges:",factors_audit())
    print("symbolic parameters p<=2 / cancellation-graph certificate Q,K,L,t,n:",parameters())
    print("small asymmetric real graph and exact inequalities:",exact_small_asym())
    print("p=3 counterexample exact decreasing quotient:",p3_break())
