#!/usr/bin/env python3
"""#403 exact author replay. No dependencies."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from collections import Counter

S=((0,1,2),(0,1,3),(1,3,4))
T=((0,1,2),(0,1,3),(1,4,5))
pairs=sorted(set(p for E in S for p in combinations(E,2)))
keys=[('a',i) for i in range(5)]+[('p',p) for p in pairs]+[('c',e) for e in S]

def vec(items):
    d=Counter()
    for k,x in items: d[k]+=x
    return tuple(d[k] for k in keys)

def seps(H):
    seen=set(); L=[]
    for e in H:
        L.append(tuple(sorted(set(e)&seen)))
        assert not L[-1] or any(set(L[-1])<=set(p) for p in H[:len(L)-1])
        seen.update(e)
    return L

def colors(H):
    R=[q for e in S for q in permutations(e)]; map_={}
    def visit(i):
        if i==len(H):
            yield tuple(map_[j] for j in range(len(map_)))
            return
        for tup in R:
            if any(u in map_ and map_[u]!=v for u,v in zip(H[i],tup)): continue
            add=[u for u in H[i] if u not in map_]
            map_.update(zip(H[i],tup))
            yield from visit(i+1)
            for u in add: del map_[u]
    yield from visit(0)

def image(m,U): return tuple(sorted(m[u] for u in U))

def price(H,m):
    return vec([(('a',v),1) for v in m]+[(('c',image(m,e)),1) for e in H]
               +[(('p',image(m,p)),-1) for p in seps(H) if len(p)==2])

def dot(u,v): return sum(x*y for x,y in zip(u,v))

def cert(P,ratio,dual,local=None,restricted=False):
    B=price(S,tuple(range(5))); assert dot(B,P)==1
    C=list(colors(T)); assert len(C)==116
    assert len(list(colors(S)))==36
    assert min(dot(price(T,h),P) for h in C)==ratio
    assert min(dot(price(S,h),P) for h in colors(S))==1
    assert sum(w for _,w in dual)==1 and all(h in C and w>0 for h,w in dual)
    avg=[sum(w*p[i] for p,w in ((price(T,m),u) for m,u in dual)) for i in range(len(keys))]
    if local:
        e,p,q,s=local
        v=vec([(('c',e),s),(('p',p),-s),(('p',q),-s)])
    else: v=[0]*len(keys)
    K=[ratio*b-a-x for b,a,x in zip(B,avg,v)]
    assert all(k>=0 for (tag,_),k in zip(keys,K) if not(restricted and tag=='p'))
    return {i:x for i,x in zip(keys,K) if x}

def actual_host(m):
    # Three coordinates each over M=(F_2)^m; XOR syntax is coordinatewise.
    q=2**m; V=list(product(range(q),repeat=3))
    R={}
    for e in S:
        ok=[]
        for x,y,z in product(V,repeat=3):
            if e==S[0]: test=x[0]==y[0] and (x[2]^y[2]^z[2])==0
            elif e==S[1]: test=x[0]==y[0] and y[1]==z[0]
            else: test=x[1]==y[0] and (x[2]^y[2]^z[2])==0
            if test: ok.append((x,y,z))
        R[e]=ok
    return V,R

def direct(H,m,R):
    # Count by enumerating first bag and indexed attachment of other bags.
    C=[]
    for e,sep in zip(H,seps(H)):
        f=image(m,e)
        perm=[f.index(m[v]) for v in e]
        bins={}
        for row in R[f]:
            arr={u:row[k] for u,k in zip(e,perm)}
            pattern=tuple(arr[v] for v in sep)
            bins.setdefault(pattern,[]).append(arr)
        C.append((sep,bins))
    d={}
    def rec(i):
        if i==len(C): return 1
        sep,bins=C[i]; s=0
        for row in bins.get(tuple(d[v] for v in sep),[]):
            new=[x for x in row if x not in d]; d.update(row)
            s+=rec(i+1)
            for x in new: del d[x]
        return s
    return rec(0)

def main():
    P=vec([(('p',(0,1)),F(1,4)),(('p',(1,3)),F(1,4))]+[(('c',e),F(1,2)) for e in S])
    dual=[((0,1,2,2,0,2),F(5,12)),((0,1,3,3,3,4),F(1,12)),((1,3,4,4,1,4),F(1,4)),
          ((3,1,0,0,3,4),F(1,6)),((3,1,4,4,3,4),F(1,12))]
    U=cert(P,F(5,4),dual,(S[1],(0,1),(1,3),F(3,4)))
    Q=vec([(('a',i),F(1,5)) for i in (0,1,3)]+[(('c',e),F(1,5)) for e in (S[0],S[2])])
    D=[((0,1,2,2,3,4),F(1,2)),((0,1,3,3,3,4),F(1,10)),((1,3,4,4,1,4),F(1,5)),
       ((3,1,0,0,0,2),F(1,5))]
    V=cert(Q,F(6,5),D,restricted=True)
    X,R=actual_host(1); hx=[]
    assert len(X)==8 and sum(map(len,R.values()))==384
    for H in (S,T):
        hom=0
        for col in colors(H):
            f=direct(H,col,R)
            assert f==2**(3*len(col)-4*dot(price(H,col),P))
            hom+=f
        hx.append(hom)
    print('true rho:',F(5,4),'pair-omitted value:',F(6,5),'residuals:',U,V)
    print('S/T color counts:',len(list(colors(S))),len(list(colors(T))))
    print('real host:',5*len(X),sum(map(len,R.values())),'hom S,T:',hx)
if __name__=='__main__': main()
