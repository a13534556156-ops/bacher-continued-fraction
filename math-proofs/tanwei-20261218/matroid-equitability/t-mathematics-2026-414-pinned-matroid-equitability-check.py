"""Tanwei #414 replay: rational row balancing, pinned repair, real graphic stars."""
from fractions import Fraction as F
from random import Random
from itertools import product


def kernel(A,n):
    R=[[F(x) for x in row] for row in A]
    piv=[]
    k=0
    for j in range(n):
        p=next((t for t in range(k,len(R)) if R[t][j]),None)
        if p is None:continue
        R[k],R[p]=R[p],R[k]
        R[k]=[x/R[k][j] for x in R[k]]
        for t,z in enumerate(R):
            if t!=k and z[j]:
                a=z[j]
                R[t]=[x-a*y for x,y in zip(z,R[k])]
        piv.append(j);k+=1
    free=next(j for j in range(n) if j not in piv)
    v=[F(0)]*n;v[free]=F(1)
    for t,j in enumerate(piv):v[j]=-R[t][free]
    assert all(sum(x*y for x,y in zip(row,v))==0 for row in A)
    return v


def arrange(values):
    m,k,d=len(values),len(values[0]),len(values[0][0])
    assert all(len(v)==k for v in values)
    assert all(max(v[j][h] for j in range(k))-min(v[j][h] for j in range(k))<=1
               for v in values for h in range(d))
    def rec(rows):
        n=len(rows[0])
        if n==1:return rows
        u=n//2
        xs={(i,j):F(u,n) for i in range(m) for j in rows[i]}
        ids=list(xs)
        ev=lambda s:[sum(xs[i,j]*values[i][j][h] for i,j in s) for h in range(d)]
        target0=ev(ids)
        marker=int(target0[-1])
        move=target0[-1]-marker
        for i,r in enumerate(rows):
            highs=[j for j in r if values[i][j][-1]]
            lows=[j for j in r if not values[i][j][-1]]
            for a,b in product(highs,lows):
                delta=min(move,xs[i,a],1-xs[i,b])
                xs[i,a]-=delta
                xs[i,b]+=delta
                move-=delta
        assert not move
        target=ev(ids)
        assert target[-1]==marker
        assert all(abs(a-b)<1 for a,b in zip(target[:-1],target0[:-1]))
        while True:
            fr=[p for p,x in xs.items() if 0<x<1]
            q=len(fr)
            if q<=2*d:break
            fr_rows=sorted({i for i,j in fr})
            A=[[int(i==v) for i,j in fr] for v in fr_rows]
            A += [[values[i][j][h] for i,j in fr] for h in range(d)]
            v=kernel(A,q)
            step=min((1-xs[p])/b if b>0 else -xs[p]/b
                     for p,b in zip(fr,v) if b)
            for p,b in zip(fr,v):xs[p]+=step*b
            assert all(0<=xs[p]<=1 for p in fr)
        assert ev(ids)==target
        left=[];right=[]; quota=[]
        for i,r in enumerate(rows):
            must=[j for j in r if xs[i,j]==1]
            hi=[j for j in r if 0<xs[i,j]<1 and values[i][j][-1]]
            lo=[j for j in r if 0<xs[i,j]<1 and not values[i][j][-1]]
            z=u-len(must)
            assert 0<=z<=len(hi)+len(lo)
            lower=max(0,z-len(lo));upper=min(z,len(hi))
            marker-=sum(values[i][j][-1] for j in must)+lower
            quota.append((r,must,hi,lo,z,lower,upper))
        assert 0<=marker<=sum(u-l for r,must,hi,lo,z,l,u in quota)
        for r,must,hi,lo,z,l,u in quota:
            a=min(marker,u-l)
            marker-=a
            l+=a
            left.append(must+hi[:l]+lo[:z-l])
            right.append([j for j in r if j not in left[-1]])
        assert marker==0
        assert sum(values[i][j][-1] for i in range(m) for j in left[i])==target[-1]
        assert all(abs(sum(values[i][j][h] for i in range(m) for j in left[i])-target0[h])<=d+1
                   for h in range(d-1))
        x,y=rec(left),rec(right)
        return [a+b for a,b in zip(x,y)]
    ans=rec([list(range(k)) for _ in range(m)])
    assert all(sorted(a)==list(range(k)) for a in ans)
    expected=[sum(v[j][h] for v in values for j in range(k))/F(k) for h in range(d)]
    dev=max(abs(sum(v[a[t]][h] for v,a in zip(values,ans))-expected[h])
            for t in range(k) for h in range(d-1))
    assert dev<= (2 if k&(k-1)==0 else 3)*(d+1)
    p=expected[-1]
    floor=p.numerator//p.denominator
    ceil=-(-p.numerator//p.denominator)
    assert all(floor<=sum(v[a[t]][-1] for v,a in zip(values,ans))<=ceil for t in range(k))
    return ans


def repair(values,need,ans):
    m,k,d=len(values),len(values[0]),len(values[0][0])
    q=max(sum(t in C for C in need) for t in range(k))
    assert all(sum(v[-1] for v in values[i])==len(need[i]) for i in range(m))
    touched=[0]*k
    for i in range(m):
        old={t for t,j in enumerate(ans[i]) if values[i][j][-1]}
        outs=sorted(old-need[i]);ins=sorted(need[i]-old)
        assert len(outs)==len(ins)
        for a,b in zip(outs,ins):
            ans[i][a],ans[i][b]=ans[i][b],ans[i][a]
            touched[a]+=1;touched[b]+=1
        assert {t for t,j in enumerate(ans[i]) if values[i][j][-1]}==need[i]
    assert max(touched)<=2*q
    expected=[sum(v[j][h] for v in values for j in range(k))/F(k) for h in range(d-1)]
    assert all(abs(sum(values[i][ans[i][t]][h] for i in range(m))-expected[h])<=2*q+3*(d+1)
               for t in range(k) for h in range(d-1))
    return touched


def tree(edges,n):
    par=list(range(n))
    def root(i):
        while par[i]!=i:i=par[i]
        return i
    assert len(edges)==n-1
    for x,y in edges:
        x,y=root(x),root(y)
        assert x!=y
        par[x]=y


def star(m):
    # Core K4 minus actual edge 01: the missing edge is the prescribed first port.
    # Every other port is another parallel 01, absent from both chosen core bases.
    ed=dict(a=(1,2),b=(2,3),c=(0,2),d=(0,3),e=(1,3))
    core=[["a","b"],["c","d","e"]]
    rows=[];need=[]
    for i in range(m):
        x,y=f"x{i}",f"y{i}"
        ed[x]=(0,4+i);ed[y]=(1,4+i)
        if i==0:
            ed["z0"]=ed[x]
            # First local row uses virtual port; second does not.
            rows.append([["z0"],[x,y]]);need.append({0})
        else:
            rows.append([[x],[y]]);need.append(set())
    G=[{f"x{i}" for i in range(m)},
       {f"y{i}" for i in range(m)},
       {"z0","a"}]
    vals=[[tuple(sum(x in S for x in row) for S in G)+
           (int(i==0 and j==1),)
           for j,row in enumerate(ar)]
          for i,ar in enumerate(rows)]
    bad=core[0]+sum((rows[i][1 if i==0 else 0] for i in range(m)),[])
    assert len(set(bad)&G[0])==m
    ans=arrange(vals)
    touched=repair(vals,need,ans)
    assert sum(touched)==2
    B=[core[t]+sum((rows[i][ans[i][t]] for i in range(m)),[]) for t in range(2)]
    assert len(set(B[0]+B[1]))==len(ed)==len(B[0]+B[1])
    for a in B:tree([ed[e] for e in a],m+4)
    report=[tuple(sum(x in S for x in t) for S in G) for t in B]
    assert all(abs(a-b)<=10 for a,b in zip(*report))
    print("graphic star",m,"arms; bad S1 split",m,0,", repaired",report)


def random_schedules():
    R=Random(414)
    count=0
    for m,k,d0 in product((6,9),(3,5,8),(2,4)):
        need=[set() for _ in range(m)]
        for t in range(k):
            for i in R.sample(range(m),R.randrange(4)):need[i].add(t)
        vals=[]
        for i in range(m):
            a=[[R.randrange(2) for _ in range(d0)] for _ in range(k)]
            for j in R.sample(range(k),len(need[i])):a[j].append(1)
            for v in a:
                if len(v)==d0:v.append(0)
            vals.append(a)
        ans=arrange(vals)
        repair(vals,need,ans)
        count+=1
    print(count,"exact vector/marker balancing cases")


if __name__=="__main__":
    random_schedules()
    for m in (9,20,60):
        star(m)
