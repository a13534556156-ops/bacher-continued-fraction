"""Tanwei #411: exact finite OR checks and high-precision asymptotic diagnostics."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import prod, factorial

def cyc(k):
    return [(i,(i+1)%k) for i in range(k)]

def path(k):
    return [(i,i+1) for i in range(k)]

def density(v,E,mu,A):
    ans=F(0)
    for x in product(range(len(mu)),repeat=v):
        ans+=prod(mu[i] for i in x)*prod(A[x[i]][x[j]] for i,j in E)
    return ans

def trace(j,mu,A):
    n=len(mu)
    D=[[x*y for x,y in zip(row,mu)] for row in A]
    V=[[F(i==j) for j in range(n)] for i in range(n)]
    for _ in range(j):
        V=[[sum(V[i][h]*D[h][j] for h in range(n)) for j in range(n)]
           for i in range(n)]
    return sum(V[i][i] for i in range(n))

def direct_or(factors):
    states=list(product(*(range(len(mu)) for mu,A in factors)))
    dist=[prod(mu[i] for (mu,A),i in zip(factors,x)) for x in states]
    adj=[[1-prod(1-A[i][j] for (mu,A),i,j in zip(factors,x,y))
          for y in states] for x in states]
    return dist,adj

def cover_sums(j,factors):
    @lru_cache(None)
    def look(l,mask):
        if not mask:return F(1)
        E=[e for i,e in enumerate(cyc(j)) if mask>>i&1]
        V={v:i for i,v in enumerate(sorted(set(sum([list(e) for e in E],[]))))}
        return density(len(V),[(V[x],V[y]) for x,y in E],*factors[l])
    A=Counter()
    m=len(factors)
    for f in product(range(m),repeat=j):
        masks=Counter()
        for h,i in enumerate(f):
            masks[i]+=1<<h
        A[len(masks)]+=prod(look(i,mask) for i,mask in masks.items())
    return A,look

def finite():
    # A is clique-on-one-atom with isolates, B is purely bipartite,
    # C is weighted non-regular. All labels use independent coordinates.
    A=([F(1,9),F(8,9)],[[1,0],[0,0]])
    B=([F(1,15),F(14,15)],[[0,F(1,8)],[F(1,8),0]])
    C=([F(1,17),F(16,17)],[[F(3,4),F(1,40)],[F(1,40),0]])
    N=0
    for factors in ([A,B,C],[A,A,B,C],[A]*5+[B]):
        p=[density(2,[(0,1)],*f) for f in factors]
        h=[density(3,path(2),*f) for f in factors]
        s=sum(p)
        T211=sum(p[j]*(sum(h)-h[j]) for j in range(len(p)))
        T111=sum(prod(p[i] for i in g) for g in product(range(len(p)),repeat=3)
                 if len(set(g))==3)
        wa=direct_or(factors)
        for j in (3,5,7):
            if len(factors)==6 and j==7: continue
            Cj,lookup=cover_sums(j,factors)
            seen=trace(j,*wa)
            whole=sum(Cj.values())
            assert (1-j*s)*whole/j**j <= seen <= whole
            if j==3:
                assert Cj[2]==3*T211 and Cj[3]==T111
            elif 1-j*s>0:
                k=(j-1)//2
                val=(1-j*s)/j**j
                assert seen >= val*T211**k/(factorial(k)*s**(k-1))
                assert seen >= val*T111**k/(factorial(j)*s**(k-1))
                tail=sorted(range(len(p)),key=lambda i:-p[i])[j-1:]
                tail_s=sum(p[i] for i in tail)
                tail_T=sum(trace(3,*factors[i]) for i in tail)
                local_U=sum(trace(j,*factor) for factor in factors)
                assert Cj[j]>=tail_s**j
                assert local_U*tail_s**(j-3)>=tail_T**(j-2)
                assert seen>=(1-j*s)*local_U
            N+=1
    assert N==8
    print("8 exact weighted OR cover checks (including mixed wedges)")

def anti():
    for n in (2,3,5,20,100,1000):
        s=F(2,3*n)
        T=F(2,9*n*n)
        for L in (5,7,9,11):
            k=(L-1)//2
            U=F(2**L-2,3**L*n**(L-1))
            assert U/(T**k/s**(k-1))==F(2**L-2,2*3**k*n**(k-1))
    print("24 exact disjoint-support, same-coordinate anti-controls")

@lru_cache(None)
def layer_counts(j):
    E=cyc(j)
    rows=[]
    for forb in range(1<<j):
        forbidden=[(1<<x)|(1<<y) for b,(x,y) in enumerate(E) if forb>>b&1]
        counts=[0]*(j+1)
        for active in range(1<<j):
            if not any(active&e==e for e in forbidden):
                counts[active.bit_count()]+=1
        rows.append((-1 if forb.bit_count()%2 else 1,counts))
    return rows

def union_cliques(j,u,m):
    powers=[u**i*(1-u)**(j-i) for i in range(j+1)]
    return sum(sign*sum(i*p for i,p in zip(c,powers))**m
               for sign,c in layer_counts(j))

def shape():
    with localcontext() as ctx:
        ctx.prec=340
        D=Decimal
        for L in (5,7,9):
            q=10**3
            m=q**L
            u=(D(L-3)/D(L))**(D(1)/D(L))/q**(L-1)
            T,U=union_cliques(3,u,m),union_cliques(L,u,m)
            a=D(L*(L-2))/D(2*L-3)
            x=(D(L-3)/D(L))**(D(1)/D(2*L-3))
            c=x**L+x**(-(L-3))
            actual=U/T**a
            assert abs(actual/c-1)<D(".04")
            print("L",L, "sharp",f"{c:.8f}","finite",f"{actual:.8f}")

if __name__=="__main__":
    finite()
    anti()
    shape()
