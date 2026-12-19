#!/usr/bin/env python3
"""Author replay #467. Exact lexicographic layers and Decimal partial sums."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import permutations,combinations
getcontext().prec=125
Z,O=D(0),D(1)
V0=(F(0),)*3


def ad(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sb(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(a,b):
    return tuple(x*b for x in a)


def su(l):
    s=V0
    for a in l:
        s=ad(s,a)
    return s


def dec(x):
    return D(x.numerator)/D(x.denominator)


def mono(a,L):
    return (-sum(dec(x)*y for x,y in zip(a,L))).exp()


def conn(n,edges,start):
    seen={start}
    while True:
        a=seen|{v for u,v in edges if u in seen}
        if a==seen:
            return a
        seen=a


def components(n,edges):
    rem=set(range(n));out=[]
    es=list(edges);es+=[(j,i) for i,j in es]
    while rem:
        s=conn(n,es,min(rem))
        rem-=s
        out.append(sorted(s))
    return out


def cycle_mean(n,es,c):
    a={}
    for e,v in zip(es,c):
        a[e]=min(v,a.get(e,v))
    ans=[]
    for k in range(2,n+1):
        for p in permutations(range(n),k):
            if p[0]!=min(p):
                continue
            e=list(zip(p,p[1:]+p[:1]))
            if all(x in a for x in e):
                ans.append(mul(su(a[x] for x in e),F(1,k)))
    return min(ans)


def exact_flow_face(n,es,c,b):
    best,x=None,None
    for ks in combinations(range(len(es)),n-1):
        es1=[es[k] for k in ks]
        if len(components(n,es1))>1:
            continue
        v=[F(0)]*len(es)
        for j,(u,w) in enumerate(es1):
            es2=es1[:j]+es1[j+1:]
            es2=es2+[(w,u) for u,w in es2]
            v[ks[j]]=sum(b[i] for i in conn(n,es2,u))
        if min(v)<0:
            continue
        val=su(mul(z,y) for z,y in zip(c,v))
        if best is None or val<best:
            best,x=val,v
    assert x is not None
    R=[(u,v,d) for (u,v),d in zip(es,c)]
    R += [(v,u,mul(d,-1)) for (u,v),d,f in zip(es,c,x) if f>0]
    dist=[V0]*n
    for _ in range(n-1):
        for u,v,d in R:
            dist[v]=min(dist[v],ad(dist[u],d))
    assert all(dist[v]<=ad(dist[u],d) for u,v,d in R)
    zero=[(u,v) for u,v,d in R if dist[v]==ad(dist[u],d)]
    rea=[conn(n,zero,u) for u in range(n)]
    lab=[min(v for v in rea[u] if u in rea[v]) for u in range(n)]
    todo=set(lab);order={}
    while todo:
        a=min(v for v in todo if not any(lab[i] in todo and lab[i]!=v and lab[j]==v
                                         for i,j in zero))
        order[a]=len(order);todo.remove(a)
    red=[sb(ad(v,dist[i]),dist[j]) for (i,j),v in zip(es,c)]
    scale=mul(min((v for v in red if v>V0),default=(F(0),F(0),F(1))),F(1,2*n))
    p=[ad(mul(dist[i],-1),mul(scale,order[lab[i]])) for i in range(n)]
    active=[]
    for e,((i,j),v) in enumerate(zip(es,c)):
        r=ad(sb(v,p[i]),p[j])
        a=(red[e]==V0 and lab[i]==lab[j])
        assert r>=V0 and (r==V0)==a
        if a:
            active.append(e)
    assert su(mul(v,w) for v,w in zip(p,b))==best
    return p,active
def balance(n,edges,W,b,z=None):
    z=[Z]*n if z is None else list(z)
    for it in range(330):
        F=[w*(z[i]-z[j]).exp() for (i,j),w in zip(edges,W)]
        grad=[-x for x in b]
        L=[[Z]*n for _ in range(n)]
        for (i,j),f in zip(edges,F):
            grad[i]+=f
            grad[j]-=f
            L[i][i]+=f; L[j][j]+=f
            L[i][j]-=f; L[j][i]-=f
        step=gauss([r[:-1] for r in L[:-1]],[-v for v in grad[:-1]])+[Z]
        v=max(map(abs,step))
        if v<D('1e-38'):
            assert max(map(abs,grad))<D('1e-36')
            return z,F
        h=min(O,O/v)
        z=[a+h*b for a,b in zip(z,step)]
    raise AssertionError("balance iterations")


def gauss(A,b):
    a=[list(r)+[w] for r,w in zip(A,b)]
    n=len(a)
    for k in range(n):
        v=max(range(k,n),key=lambda i:abs(a[i][k]))
        a[v],a[k]=a[k],a[v]
        assert a[k][k]
        for j in range(k+1,n):
            p=a[j][k]/a[k][k]
            for l in range(k+1,n+1):
                a[j][l]-=p*a[k][l]
    x=[Z]*n
    for i in range(n-1,-1,-1):
        x[i]=(a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,n)))/a[i][i]
    return x



def lex_layers(n,edges,c,w,supply):
    G=[[i] for i in range(n)]
    S=[V0]*n;z=[Z]*n
    history=[]
    while len(G)>1:
        m=len(G)
        g={i:k for k,V in enumerate(G) for i in V}
        live=[e for e,(i,j) in enumerate(edges) if g[i]!=g[j]]
        es=[(g[edges[e][0]],g[edges[e][1]]) for e in live]
        cd=[ad(sb(c[e],S[edges[e][0]]),S[edges[e][1]]) for e in live]
        lam=cycle_mean(m,es,cd)
        h=None
        for a,d in sorted(supply.items()):
            b=[sum(d[i] for i in V) for V in G]
            if any(b):
                h=a
                break
        l=lam if h is None else min(lam,h)
        if l!=h:
            b=[F(0)]*m
        p,act=exact_flow_face(m,es,[sb(x,l) for x in cd],b)
        for j,V in enumerate(G):
            for i in V:
                S[i]=ad(S[i],p[j])
        groups=components(m,[es[e] for e in act])
        for H in groups:
            if len(H)==1:
                assert not b[H[0]]
                continue
            ids={i:j for j,i in enumerate(H)}
            ee=[e for e in act if es[e][0] in ids]
            we=[w[live[e]]*(z[edges[live[e]][0]]-z[edges[live[e]][1]]).exp() for e in ee]
            cor,_=balance(len(H),[(ids[es[e][0]],ids[es[e][1]]) for e in ee],we,
                          [dec(b[i]) for i in H])
            for j,i in enumerate(H):
                for v in G[i]:
                    z[v]+=cor[j]
        G=[[i for v in H for i in G[v]] for H in groups]
        assert len(G)<m
        history.append(l)
    return [ad(sb(c[e],S[i]),S[j]) for e,(i,j) in enumerate(edges)],[
        w[e]*(z[i]-z[j]).exp() for e,(i,j) in enumerate(edges)],history


def verify(n,es,r,k,supply):
    for mask in range(1,2**n-1):
        a=[e for e,(i,j) in enumerate(es) if (mask>>i)&1 and not (mask>>j)&1]
        b=[e for e,(i,j) in enumerate(es) if not (mask>>i)&1 and (mask>>j)&1]
        m=min(r[e] for e in a+b)
        t=F(0)
        for v,d in supply.items():
            z=sum(d[i] for i in range(n) if (mask>>i)&1)
            assert not z or v>=m
            if v==m:
                t+=z
        assert abs(sum(k[e] for e in a if r[e]==m)-sum(k[e] for e in b if r[e]==m)-dec(t))<D('1e-34')
    return 2**n-2


def make(a):
    return tuple(map(F,a))


def run(name,coords,demands,expected,Lset,levels,tol):
    n=len(coords)
    es=[(i,j) for i in range(n) for j in range(n) if i!=j]
    c=[make(coords[i][j]) for i,j in es]
    demand={make(h):list(map(F,b)) for h,b in demands.items()}
    w=[O]*len(es)
    r,k,l=lex_layers(n,es,c,w,demand)
    assert l==list(map(make,levels)),(l,levels)
    for e,x in expected.items():
        assert r[es.index(e)]==make(x),(e,r,x)
    cutct=verify(n,es,r,k,demand)
    prev=None
    errors=[]
    for L in Lset:
        weights=[mono(a,L) for a in c]
        b=[sum(mono(a,L)*dec(d[i]) for a,d in demand.items()) for i in range(n)]
        prev,Fx=balance(n,es,weights,b,prev)
        errors.append(max(abs(x/(a*mono(u,L))-1) for x,a,u in zip(Fx,k,r)))
    assert errors[-1]<D(tol) and errors[-1]<errors[0]/D('1.6'), (name,errors)
    print(name,"layers",[tuple(str(v) for v in h) for h in l],"total arc checks:",
          len(es)*len(Lset),"last error",f"{errors[-1]:.3E}")
    return cutct,len(es)*len(Lset)


def scales(vals):
    out=[]
    for t in map(D,vals):
        l=(O/t).ln()
        out.append((O/t,l,l.ln()))
    return out


def analytic_remainder():
    c=[3,6,3,5,6,5]
    es=[(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]
    prev=None
    for T in map(D,('.65','.44','.31','.22','.15','.11')):
        t=(-O/T).exp()
        weights=[(-D(v)/T).exp() for v in c]
        prev,X=balance(3,es,weights,[t,-t+2*t*t,-2*t*t],prev)
        p=X[0]/t; q=X[1]/(2*t*t)
        pp=1-2*t+2*t*t; qq=1-t-t*t
        assert abs(p-pp)<7*t**3
        assert abs(q-qq)<10*t**3
    print("analytic two-term correction: six independent finite-temperature solves")


def main():
    x=None
    A=run("polynomial forcing over exponential edges",
          [[x,(1,0,0)],[(3,0,0),x]],{(0,2,0):[2,-2]},
          {(0,1):(0,2,0),(1,0):(4,-2,0)},
          scales(('.3','.23','.16','.11','.075','.052','.039')) ,[(0,2,0)],'1e-8')
    B=run("same exponential order, polynomial split",
          [[x,(3,0,0),(6,0,0)],[(3,0,0),x,(5,0,0)],[(6,0,0),(5,0,0),x]],
          {(1,0,0):[1,-1,0],(1,2,0):[0,2,-2]},
          {(0,1):(1,0,0),(0,2):(1,2,0),(1,2):(2,2,0)},
          scales(('.31','.235','.17','.115','.081','.058')) ,[(1,0,0),(1,2,0)],'.01')
    C=run("third-scale tie breaking with logarithmic forcing",
          [[x,(0,1,0)],[(0,1,0),x]],{(0,1,-2):[1,-1]},
          {(0,1):(0,1,-2),(1,0):(0,1,2)},
          [(l.exp(),l,l.ln()) for l in map(D,('2','3','5','9','15','23','35'))],
          [(0,1,-2)],'2e-6')
    D0=run("fractional exponents in cheaper-chain/directed-arc crossover",
          [[x,(2,0,0),(3,0,0)],[(2,0,0),x,(2,0,0)],[(3,0,0),(2,0,0),x]],
          {(1,-1,0):[1,0,-1]},
          {(0,2):(1,-1,0),(0,1):(1,'-.5',0),(1,2):(1,'-.5',0)},
          scales(('.3','.22','.16','.11','.077','.057','.04','.028','.019','.013')),
          [(1,-1,0),(1,'-.5',0)],'.14')
    analytic_remainder()
    print("cut-scale checks:",sum(r[0] for r in (A,B,C,D0)),
          "numerical finite-temperature edge comparisons:",sum(r[1] for r in (A,B,C,D0)))
    print("OK: author replay, not an independent/formal verification.")


if __name__=="__main__":
    main()
