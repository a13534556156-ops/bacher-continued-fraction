#!/usr/bin/env python3
"""Author replay #466: exact rational layer LP certificates and Decimal flow replay."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import combinations, permutations
getcontext().prec=110
Z,O=D(0),D(1)


def dec(a):
    return D(a.numerator)/D(a.denominator) if isinstance(a,Q) else D(a)


def components(n,arcs):
    groups=list(range(n))
    for u,v in arcs:
        a,b=groups[u],groups[v]
        if a!=b:
            groups=[a if x==b else x for x in groups]
    return [[i for i in range(n) if groups[i]==a] for a in sorted(set(groups))]


def cycle_mean(n,edges,cost):
    M={}
    for (u,v),c in zip(edges,cost):
        M[u,v]=min(M.get((u,v),c),c)
    best=None
    for k in range(2,n+1):
        for path in permutations(range(n),k):
            if path[0]!=min(path):
                continue
            arcs=list(zip(path,path[1:]+path[:1]))
            if all(e in M for e in arcs):
                value=sum(M[e] for e in arcs)/k
                best=value if best is None else min(best,value)
    assert best is not None
    return best


def explore(n,arcs,start):
    u={start}
    while True:
        v=u|{k for j,k in arcs if j in u}
        if v==u:
            return u
        u=v


def mincost_certificate(n,es,c,b):
    best=None
    for ii in combinations(range(len(es)),n-1):
        tree=[es[k] for k in ii]
        if len(components(n,tree))!=1:
            continue
        x=[Q(0)]*len(c)
        for j,(u,v) in enumerate(tree):
            rest=tree[:j]+tree[j+1:]
            arcs=rest+[(b,a) for a,b in rest]
            x[ii[j]]=sum(b[k] for k in explore(n,arcs,u))
        if min(x)<0:
            continue
        f=sum(y*z for y,z in zip(c,x))
        if best is None or f<best[0]:
            best=f,x
    assert best is not None
    f,x=best
    residual=[(u,v,g) for (u,v),g in zip(es,c)]
    residual += [(v,u,-g) for (u,v),g,j in zip(es,c,x) if j>0]
    d=[Q(0)]*n
    for _ in range(n-1):
        for i,j,g in residual:
            d[j]=min(d[j],d[i]+g)
    assert all(d[j]<=d[i]+g for i,j,g in residual)
    zero=[(i,j) for i,j,g in residual if g+d[i]-d[j]==0]
    reach=[explore(n,zero,i) for i in range(n)]
    labels=[min(j for j in reach[i] if i in reach[j]) for i in range(n)]
    order={}
    todo=set(labels)
    while todo:
        m=min(v for v in todo if not any(labels[i] in todo and labels[i]!=v and labels[j]==v
                                        for i,j in zero))
        order[m]=len(order)
        todo.remove(m)
    pos=[g+d[i]-d[j] for (i,j),g in zip(es,c) if g+d[i]-d[j]>0]
    small=(min(pos)/(2*n)) if pos else Q(1)
    p=[-d[i]+small*order[labels[i]] for i in range(n)]
    active=[]
    for k,((i,j),g) in enumerate(zip(es,c)):
        rr=g-p[i]+p[j]
        should=(g+d[i]-d[j]==0 and labels[i]==labels[j])
        assert (rr==0)==should and rr>=0
        if rr==0:
            active.append(k)
    assert sum(a*b for a,b in zip(p,b))==f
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


def filtration(n,edges,c,w,demands):
    P=[[i] for i in range(n)]
    s=[Q(0)]*n
    z=[Z]*n
    history=[]
    while len(P)>1:
        old=len(P)
        which={v:k for k,part in enumerate(P) for v in part}
        active=[e for e,(i,j) in enumerate(edges) if which[i]!=which[j]]
        es=[(which[edges[e][0]],which[edges[e][1]]) for e in active]
        ds=[c[e]-s[edges[e][0]]+s[edges[e][1]] for e in active]
        lam=cycle_mean(old,es,ds)
        nu=None
        for h,b0 in sorted(demands.items()):
            b=[sum(b0[i] for i in part) for part in P]
            if any(b):
                nu=h
                break
        l=lam if nu is None else min(nu,lam)
        if nu!=l:
            b=[Q(0)]*old
        p,E=mincost_certificate(old,es,[x-l for x in ds],b)
        for j,V in enumerate(P):
            for i in V:
                s[i]+=p[j]
        groups=components(old,[es[e] for e in E])
        for G in groups:
            if len(G)==1:
                assert b[G[0]]==0
                continue
            ids={v:j for j,v in enumerate(G)}
            EE=[e for e in E if es[e][0] in ids]
            ww=[]
            for k in EE:
                e=active[k]
                i,j=edges[e]
                ww.append(w[e]*(z[i]-z[j]).exp())
            shifts,_=balance(len(G),[(ids[es[k][0]],ids[es[k][1]]) for k in EE],
                             ww,[dec(b[i]) for i in G])
            for j,i in enumerate(G):
                for v in P[i]:
                    z[v]+=shifts[j]
        new=[[j for i in G for j in P[i]] for G in groups]
        assert len(new)<old
        history.append((l,old,len(new)))
        P=new
    return [v-s[i]+s[j] for (i,j),v in zip(edges,c)],[a*(z[i]-z[j]).exp()
                                                     for (i,j),a in zip(edges,w)],history


def cut_checks(n,edges,r,k,demand):
    seen=0
    for mask in range(1,(1<<n)-1):
        O1=[e for e,(i,j) in enumerate(edges) if (mask>>i)&1 and not (mask>>j)&1]
        I1=[e for e,(i,j) in enumerate(edges) if not (mask>>i)&1 and (mask>>j)&1]
        ell=min(r[e] for e in O1+I1)
        b=Q(0)
        for h,v in demand.items():
            s=sum(v[j] for j in range(n) if (mask>>j)&1)
            assert not s or h>=ell
            if h==ell:
                b+=s
        rr=sum(k[e] for e in O1 if r[e]==ell)-sum(k[e] for e in I1 if r[e]==ell)
        assert abs(rr-dec(b))<D('1e-34')
        seen+=1
    return seen


def case(name,c,demand,old_exponents=None,weights=None,parallel=None):
    n=len(c)
    es=[(i,j) for i in range(n) for j in range(n) if i!=j and c[i][j] is not None]
    cs=[Q(c[i][j]) for i,j in es]
    W=[D(weights.get((i,j),1) if weights else 1) for i,j in es]
    if parallel:
        for (i,j),x,w in parallel:
            es.append((i,j))
            cs.append(Q(x))
            W.append(D(w))
    DM={Q(h):list(map(Q,b)) for h,b in demand.items()}
    r,k,hist=filtration(n,es,cs,W,DM)
    if old_exponents:
        for (i,j),v in old_exponents.items():
            assert r[es.index((i,j))]==v, (name,r,hist)
    nc=cut_checks(n,es,r,k,DM)
    count=0
    errs=[]
    z=None
    for T in map(D,('1.1','.72','.44','.28','.18','.12','.081','.057')):
        ws=[w*(-dec(v)/T).exp() for w,v in zip(W,cs)]
        actual_b=[sum(dec(vec[i])*(-dec(h)/T).exp() for h,vec in DM.items()) for i in range(n)]
        z,f=balance(n,es,ws,actual_b,z)
        ratios=[v/(a*(-dec(x)/T).exp()) for v,a,x in zip(f,k,r)]
        count+=len(ratios)
        errs.append(max(abs(x-1) for x in ratios))
    assert errs[-1]<D('4e-5') and errs[-1]<errs[0]/10,(name,errs)
    print(name,"layers",[(str(a),b,c) for a,b,c in hist],"cuts",nc,
          "final relative error",f"{errs[-1]:.4E}","edges",len(es))
    return count,nc,es,r,k,hist


def main():
    cases=[]
    cases.append(case("forced cascade",[[None,3,6],[3,None,5],[6,5,None]],
                      {1:[1,-1,0],2:[0,2,-2]},
                      {(0,1):1,(0,2):2,(1,0):5,(2,0):10,(1,2):3,(2,1):7}))
    cases.append(case("cycle + bridge at same level",[[None,1,3],[1,None,4],[5,6,None]],
                      {1:[3,0,-3]}, {(0,1):1,(1,0):1,(0,2):1},
                      {(0,1):4,(0,2):2}))
    cases.append(case("two directed branches",
                      [[None,2,3,8],[6,None,6,3],[5,6,None,2],[5,5,5,None]],
                      {1:[5,0,0,-5]}, {(0,1):1,(0,2):1,(1,3):1,(2,3):1},
                      {(2,3):9},[((0,1),2,3)]))
    cases.append(case("cycle before smaller forced flow",
                      [[None,1,4],[1,None,6],[6,6,None]],
                      {3:[0,1,-1]}, {(0,1):1,(1,0):1,(0,2):3}))
    cases.append(case("no demand",[[None,2,7],[4,None,5],[9,11,None]],{},
                      {(0,1):3,(1,0):3}))
    es,r,k=cases[2][2:5]
    a0=k[es.index((0,1))]+k[-1]
    assert abs(a0-2)<D('1e-34')
    assert abs(k[es.index((0,2))]-3)<D('1e-34')
    # Three positive normalized diamond-Laplacian constants: 5 and (15 +- sqrt(33))/2.
    L=[[Z]*4 for _ in range(4)]
    for (i,j),v,t in zip(es,k,r):
        if t==1:
            L[i][i]+=v;L[j][j]+=v;L[i][j]-=v;L[j][i]-=v
    assert abs(sum(L[i][i] for i in range(4))-20)<D('1e-34')
    assert abs(sum(L[i][j]*L[j][i] for i in range(4) for j in range(4))-154)<D('1e-33')
    print("exact cut-scale orders / numerical leading balances:",sum(a[1] for a in cases))
    print("numerical raw-arc / predicted leading ratio values:",sum(a[0] for a in cases))
    print("OK: author replay, not a formal or independent verification.")


if __name__=="__main__":
    main()
