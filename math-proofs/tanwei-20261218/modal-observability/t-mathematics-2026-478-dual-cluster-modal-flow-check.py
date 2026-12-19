#!/usr/bin/env python3
"""#478: dual-tree min-cost flow, exact coalescent constants, and replay."""
from collections import defaultdict, deque
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod
from random import Random

getcontext().prec=125


def lead(a,b):
    for k,(u,v) in enumerate(zip(a,b)):
        if u!=v:
            return k,v-u
    raise ValueError('identical inputs')


def tab(z):
    return {(i,j):lead(z[i],z[j]) for i,j in combinations(range(len(z)),2)}


def clusters(I,T,hp=0):
    """(interval of leaves, increment, children), where leaves have increment zero."""
    if len(I)==1:
        return I,0,()
    h=min(T[i,j][0] for i,j in combinations(I,2))
    groups=[]
    for i in I:
        for g in groups:
            if T[g[0],i][0]>h:
                g.append(i)
                break
        else:
            groups.append([i])
    return I,h-hp,tuple(clusters(tuple(g),T,h) for g in groups)


def pc(I,T):
    return sum(T[x][0] for x in combinations(I,2))


class MinFlow:
    def __init__(self):
        self.G=defaultdict(list)

    def edge(self,a,b,c):
        e=[b,c,1,None]
        r=[a,-c,0,e]
        e[-1]=r
        self.G[a].append(e)
        self.G[b].append(r)
        return e

    def marginal(self,a,b,c,cap):
        for j in range(cap):
            self.edge(a,b,c*j)

    def augment(self,start,end):
        dist={start:0}
        for _ in range(len(self.G)-1):
            change=False
            for a,adj in self.G.items():
                if a not in dist:
                    continue
                for b,c,k,r in adj:
                    if k and (b not in dist or dist[a]+c<dist[b]):
                        dist[b]=dist[a]+c
                        change=True
            if not change:
                break
        if end not in dist:
            return None
        # Find a simple shortest path in the tight-edge graph.
        stack=deque([start])
        via={start:None}
        while stack and end not in via:
            a=stack.popleft()
            for e in self.G[a]:
                b,c,k,_=e
                if k and b in dist and dist[a]+c==dist[b] and b not in via:
                    via[b]=(a,e)
                    stack.append(b)
        assert end in via
        b=end
        while b!=start:
            a,e=via[b]
            e[2]-=1
            e[-1][2]+=1
            b=a
        return dist[end]


def flow_cost(b,d,V,U):
    n,m=len(b[0]),len(b)
    I=tuple(range(n))
    mode=clusters(I,V)
    G=MinFlow()
    start,end='source','sink'
    srefs=[G.edge(start,('x',i),0) for i in I]
    trefs=[]
    for h in range(m):
        if not d[h]:
            continue
        rr=tuple(range(len(d[h])))
        tm=clusters(rr,U[h])
        for i in I:
            if b[h][i] is not None:
                G.edge(('x',i),('m',h,(i,)),b[h][i])
        node=('join',h)
        def up(tr,parent):
            ids,inc,ch=tr
            cur=('m',h,ids)
            G.marginal(cur,parent,inc,min(len(ids),len(rr)))
            for c in ch:
                up(c,cur)
        up(mode,node)
        def down(tr,parent):
            ids,inc,ch=tr
            cur=('t',h,ids)
            G.marginal(parent,cur,inc,min(len(ids),n))
            for c in ch:
                down(c,cur)
            if not ch:
                trefs.append(G.edge(cur,end,d[h][ids[0]]))
        down(tm,node)
    out=[0]
    prev_s,prev_t=set(),set()
    while True:
        a=G.augment(start,end)
        if a is None:
            return out
        out.append(out[-1]+a)
        cur_s={i for i,e in enumerate(srefs) if not e[2]}
        cur_t={i for i,e in enumerate(trefs) if not e[2]}
        assert prev_s<=cur_s and prev_t<=cur_t and len(cur_s)==len(cur_t)==len(out)-1
        if len(out)>=3:
            assert a>=out[-2]-out[-3]
        prev_s,prev_t=cur_s,cur_t


def brute(b,d,V,U):
    m,n=len(b),len(b[0])
    vals=[{k:min(sum(d[h][r] for r in J)+pc(J,U[h])
                 for J in combinations(range(len(d[h])),k))
                 for k in range(len(d[h])+1)} for h in range(m)]
    out={}
    for f in product(*[[-1]+[h for h in range(m) if b[h][i] is not None] for i in range(n)]):
        groups=[tuple(i for i in range(n) if f[i]==h) for h in range(m)]
        if any(len(J)>len(d[h]) for h,J in enumerate(groups)):
            continue
        q=sum(vals[h][len(J)]+sum(b[h][i] for i in J)+pc(J,V)
              for h,J in enumerate(groups))
        k=n-f.count(-1)
        out[k]=min(q,out.get(k,q))
    return [out[k] for k in range(len(out))]


def balanced(m,b,V):
    tree=clusters(tuple(range(len(b))),V)
    def rec(t):
        I,inc,ch=t
        if not ch:
            return [(b[I[0]],I[0])]
        a=sorted(z for c in ch for z in rec(c))
        return [(x+inc*(j//m),i) for j,(x,i) in enumerate(a)]
    out=[0]
    for a,i in rec(tree):
        out.append(out[-1]+a)
    weak=max(b[i]+sum(inc*((len(I)-1)//m) for I,inc in ancestral(tree,i))
             for i in range(len(b)))
    assert weak==out[-1]-out[-2]
    return out


def ancestral(t,i):
    I,inc,ch=t
    if i in I:
        yield I,inc
        for c in ch:
            yield from ancestral(c,i)


def determinant(M):
    M=[list(r) for r in M]
    out=D(1)
    for j in range(len(M)):
        i=max(range(j,len(M)),key=lambda x:abs(M[x][j]))
        if not M[i][j]:
            return D(0)
        if i!=j:
            M[i],M[j]=M[j],M[i]
            out=-out
        a=M[j][j]
        out*=a
        for i in range(j+1,len(M)):
            c=M[i][j]/a
            for k in range(j+1,len(M)):
                M[i][k]-=c*M[j][k]
    return out


def Bmatrix(L,T,b,d,a,w,e):
    val=lambda x:sum(D(v)*e**j for j,v in enumerate(x))
    ls=[val(x) for x in L]
    rows=[]
    for h,ts in enumerate(T):
        for r,t in enumerate(ts):
            z=val(t)
            rows.append([D(0) if b[h][i] is None else
                         D(w[h][r]*a[h][i])*e**(b[h][i]+d[h][r])*(-x*z).exp()
                         for i,x in enumerate(ls)])
    return rows


def mixed_poly_coeff(L,T,b,d,a,w,qr):
    """All roots tend to 0 here; use exact double confluent limit matrices."""
    assert all(p[0]==0 for p in L) and all(p[0]==0 for t in T for p in t)
    m,n=len(T),len(L)
    V=tab(L)
    U=list(map(tab,T))
    rows=[(h,r) for h,x in enumerate(T) for r in range(len(x))]
    ef=[F(1)]
    sign=lambda seq:(-1)**sum(a>b for a,b in combinations(seq,2))
    for k,q in enumerate(qr[1:],1):
        Ek=F(0)
        for J in combinations(rows,k):
            JU=[tuple(r for hh,r in J if h==hh) for h in range(m)]
            rowcost=sum(d[h][r] for h,r in J)+sum(pc(s,U[h]) for h,s in enumerate(JU))
            rowcoef=prod(w[h][r] for h,r in J)*prod(
                U[h][i,j][1] for h,s in enumerate(JU) for i,j in combinations(s,2))
            rowcoef*=prod(F((-1)**(len(s)*(len(s)-1)//2),
                            prod(factorial(i) for i in range(len(s)))) for s in JU)
            for I in combinations(range(n),k):
                Lcoef=F(0)
                for f in product(*[[h for h in range(m) if b[h][i] is not None] for i in I]):
                    IV=[tuple(i for i,z in zip(I,f) if z==h) for h in range(m)]
                    if any(len(s)!=len(t) for s,t in zip(IV,JU)):
                        continue
                    cost=rowcost+sum(pc(s,V) for s in IV)+sum(b[h][i] for i,h in zip(I,f))
                    if cost!=q:
                        assert cost>=q
                        continue
                    coef=sign([i for s in IV for i in s])*prod(a[h][i] for i,h in zip(I,f))
                    coef*=prod(V[p][1] for s in IV for p in combinations(s,2))
                    Lcoef+=coef*rowcoef
                Ek+=Lcoef*Lcoef
        assert Ek>0
        ef.append(Ek)
    return ef


def check_constants(L,T,b,d,a,w,qr):
    C=mixed_poly_coeff(L,T,b,d,a,w,qr)
    cnt=0
    for e in map(D,('0.00002','0.000002')):
        M=Bmatrix(L,T,b,d,a,w,e)
        for k,q in enumerate(qr[1:],1):
            v=sum(determinant([[M[j][i] for i in I] for j in J])**2
                  for J in combinations(range(len(M)),k)
                  for I in combinations(range(len(L)),k))
            want=D(C[k].numerator)/D(C[k].denominator)
            assert abs(v/e**(2*q)/want-1)<50*e
            cnt+=1
    return cnt


def poly_set(rng,n,zeros=True):
    P=set()
    while len(P)<n:
        P.add((0 if zeros else rng.randrange(3),)+tuple(rng.randrange(2) for _ in range(5)))
    return sorted(P)


def main():
    rng=Random(478)
    checks=0
    for _ in range(68):
        n,m=rng.randint(2,7),rng.randint(1,3)
        P=poly_set(rng,n,False)
        T=[poly_set(rng,rng.randint(1,4),False) for h in range(m)]
        V,U=tab(P),list(map(tab,T))
        b=[[rng.randrange(4) if rng.random()<.76 else None for i in range(n)] for h in range(m)]
        d=[[rng.randrange(4) for i in R] for R in T]
        x=flow_cost(b,d,V,U)
        assert x==brute(b,d,V,U)
        checks+=len(x)-1
    balanced_checks=0
    for _ in range(26):
        n,m=rng.randint(2,7),rng.randint(1,3)
        V=tab(poly_set(rng,n,False))
        b=[rng.randrange(3) for i in range(n)]
        r=(n+m-1)//m
        T=[[(i,) for i in range(r)] for h in range(m)]
        x=flow_cost([b]*m,[[0]*r for h in range(m)],V,list(map(tab,T)))
        assert x==balanced(m,b,V)
        balanced_checks+=n

    symmetric_clock=0
    for _ in range(20):
        n,m,r=rng.randint(2,7),rng.randint(1,3),rng.randint(1,4)
        V=tab(poly_set(rng,n,False))
        U=tab(poly_set(rng,r,False))
        d=[rng.randrange(4) for i in range(r)]
        b=[rng.randrange(4) for i in range(n)]
        modes=balanced(m,b,V)
        tc=[min(sum(d[j] for j in I)+pc(I,U) for I in combinations(range(r),k))
            for k in range(r+1)]
        hope=[]
        for k in range(min(n,m*r)+1):
            q,s=divmod(k,m)
            hope.append(modes[k]+(m-s)*tc[q]+(s*tc[q+1] if s else 0))
        got=flow_cost([b]*m,[d]*m,V,[U]*m)
        assert hope==got
        symmetric_clock+=len(hope)-1

    cnt=0
    block_cases=[
        ([(0,0,0,0),(0,1,0,0),(0,1,0,1)], [[(0,0,0),(0,0,1)],[(0,1,0)]],
         [[0,0,0],[0,0,0]], [[0,0],[0]], [[1,1,1],[1,2,4]], [[1,1],[1]]),
        ([(0,0,0,0),(0,1,0,0),(0,1,0,1)], [[(0,0,0),(0,0,1)],[(0,1,0)]],
         [[0,0,0],[0,None,None]], [[0,0],[0]], [[1,1,1],[1,0,0]], [[1,1],[1]]),
        ([(0,0,0),(0,0,1),(0,1,0),(0,2,0)],
         [[(0,0,0),(0,0,1),(0,1,0)],[(0,1,0),(0,1,2)]],
         [[0,0,1,0],[0,2,0,None]], [[0,1,0],[0,0]],[[2,5,3,7],[5,2,11,0]],[[2,1,3],[2,1]])
    ]
    for L,T,b,d,a,w in block_cases:
        q=flow_cost(b,d,tab(L),list(map(tab,T)))
        cnt+=check_constants(L,T,b,d,a,w,q)

    # Fixed second time at 1. Check three exact constants, including a special
    # full-support cancellation: its det starts at eps**5 rather than eps**3.
    for b2,amp2,rpow,coef in [
            ([0,0,0],[1,2,4],3,F(1,7)),([0,None,None],[1,0,0],5,F(1,4)),
            ([0,0,0],[1,2,2],5,F(1,4))]:
        L=[(0,0,0,0),(0,1,0,0),(0,1,0,1)]
        T=[[(0,0,0),(0,0,1)],[(1,)]]
        q=flow_cost([[0]*3,b2],[[0,0],[0]],tab(L),list(map(tab,T)))
        assert q[-1]==(5 if b2[1] is None else 3)
        for e in map(D,('0.00001','0.000001')):
            M=Bmatrix(L,T,[[0]*3,b2],[[0,0],[0]],[[1]*3,amp2],[[1,1],[1]],e)
            E2=sum(determinant([[M[j][i] for i in I] for j in J])**2
                   for J in combinations(range(3),2) for I in combinations(range(3),2))
            r=determinant(M)**2/(E2*e**(2*rpow))
            assert abs(r/(D(coef.numerator)/D(coef.denominator))-1)<20*e
            cnt+=1

    # Both axes have multiple limiting groups. The double-confluent
    # determinant of value/derivative rows and columns here is -exp(-2).
    L=[(1,0,0),(1,0,1),(2,0,0)]
    T=[[(0,0),(0,1),(1,0)]]
    assert flow_cost([[0]*3],[[0]*3],tab(L),list(map(tab,T)))==[0,0,0,3]
    for e in map(D,('0.00001','0.000001')):
        M=Bmatrix(L,T,[[0]*3],[[0]*3],[[1]*3],[[1]*3],e)
        y=determinant(M)
        assert abs(-y/e**3/D(-2).exp()-1)<6*e
        E2=sum(determinant([[M[j][i] for i in I] for j in J])**2
                   for J in combinations(range(3),2) for I in combinations(range(3),2))
        assert abs(y*y/(E2*e**6)*(4*(D(1).exp()-1)**2)-1)<12*e
        cnt+=2

    print('exact flow vs enumeration cardinalities:',checks,'; pure mode balanced:',balanced_checks,'; replicated clock:',symmetric_clock)
    print('mixed coalescence/prefactor replay comparisons:',cnt)
    print('generic 3-mode coefficient 1/7 at eps^6; sparse and special dense: 1/4 at eps^10')
    print('author replay: PASS')


if __name__=='__main__':
    main()
