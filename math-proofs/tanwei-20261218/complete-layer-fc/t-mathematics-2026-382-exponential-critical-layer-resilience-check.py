#!/usr/bin/env python3
"""TV #382 exact finite certification; Python standard library only."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random


def subs(U):
    s=U
    while True:
        yield s
        if not s:
            break
        s=(s-1)&U


def perfect(adj):
    mate={}
    def augment(y,seen):
        for x in adj[y]:
            if x in seen:
                continue
            seen.add(x)
            if x not in mate or augment(mate[x],seen):
                mate[x]=y
                return True
        return False
    for y in sorted(adj,key=lambda y:(len(adj[y]),y)):
        assert augment(y,set())
    return mate


def transport(B,U):
    Q={x for x in subs(U) if any(x&b==b for b in B)}
    cache={}
    seen=set()
    for r in subs(U):
        for z in Q:
            c=r&z
            v=r^z
            key=(c,v)
            if key not in cache:
                hull=c|v
                P={b&v for b in B if b&hull==b}
                V={x for x in subs(v) if any(x&p==p for p in P)}
                S={v^x for x in V}
                label={y:min(p for p in P if y&p==p) for y in V}
                cache[key]=perfect({y:[s for s in S if s|label[y]==y] for y in V})
            y=c|cache[key][r&v]
            z2=c|(v^(y&v))
            assert y&z2==c and y|z2==r|z
            assert y in Q and (y,z2) not in seen and any(r|b==y for b in B)
            seen.add((y,z2))
            yield r,y
    assert len(seen)==(U+1)*len(Q)


def closure(G):
    B=set()
    for x in G:
        B|={x}|{x|a for a in B}
    return B


def layer(d,k):
    return {sum(1<<i for i in S) for S in combinations(range(d),k)}


def volume(n,t):
    if t<0:
        return 0
    t=min(t,n)
    a=ans=1
    for j in range(1,t+1):
        a=a*(n-j+1)//j
        ans+=a
    return ans


def padding_budget(d,k,s,L):
    return (F(volume(d,k-L-1)+s*(volume(k,L)-1),1<<d)
            +F(d*s,k*comb(d,k)))


def exact_padding_control(d,k,B,E,L):
    U=(1<<d)-1
    Q={x for x in subs(U) if any(x&b==b for b in B)}
    G=layer(d,k)-E
    assert all(a|g in B for a in B for g in G)
    C=closure(G)
    t={x for x in Q-B if x.bit_count()>=k}
    bad=set()
    count=0
    routes=0
    for r,y in transport(B,U):
        routes+=1
        if y not in t:
            continue
        count+=1
        bad.add(r)
        w=r.bit_count()
        if w<k-L:
            continue
        if w<k:
            assert any(r&x==r and x&y==x for x in E)
        else:
            assert r not in C
    assert count==(U+1)*len(t)
    assert F(len(t),len(Q))<=F(len(bad),U+1)<=padding_budget(d,k,len(E),L)
    # Directly check the k-root double count at every rank.
    for j in range(k,d+1):
        miss=sum(x.bit_count()==j and x not in C for x in range(U+1))
        assert miss*k*comb(d,k)<=len(E)*j*comb(d,j)
    return routes,count


def critical(d):
    n=d-1
    j,a,b=0,1,1
    while (n-j)*a>=b:
        j+=1
        a=a*(n-j+1)//j
        b+=a
    return j+1


@lru_cache(None)
def slack(d,k):
    b=comb(d-1,k-1)
    chi=1-F(volume(d-1,k-2),(k-1)*b)
    return min(chi,F(1,d-1)),b


def best_kcap(d,k,eta):
    r=k-1
    lo,hi=r-1,d+1
    while hi-lo>1:
        m=(lo+hi)//2
        if eta*(1<<(m-1)) >= d**3*(d+1)*comb(m,r):
            lo=m
        else:
            hi=m
    if lo<r:
        return lo,0
    return lo,(eta*(1<<(lo-1)))//(d**3*(d+1))


def best_padding(d,k):
    # Once the prefix test admits a positive numerator, B_L only grows.
    # When the upper bound with its numerator replaced by 1/[d(d-1)]
    # has fallen below the best result, no later L can improve it.
    M=1<<d
    bound=F(1,d*(d-1))
    A=volume(d,k-1)
    old=comb(d,k-1)
    v=1
    B=0
    best=(0,0)
    r=F(d,k*comb(d,k))
    for L in range(k+1):
        den=r+F(B,M)
        if bound//den<=best[0] and best[0]>0:
            break
        q=(bound-F(A,M))//den
        if q>best[0]:
            best=(q,L)
        if L==k:
            break
        A-=old
        old=old*(k-1-L)//(d-(k-1-L)+1)
        v=v*(k-L)//(L+1)
        B+=v
    return best


def certify(d):
    k=critical(d)
    eta,b=slack(d,k)
    assert 2*(k-1)>=d and eta>=0
    a,L=best_padding(d,k)
    K,s=best_kcap(d,k,eta)
    cap=min(a,s,b-1)
    assert cap>0 and padding_budget(d,k,cap,L)*d*(d-1)<=1
    assert eta*(1<<(K-1)) >= d**3*(d+1)*max(cap,comb(K,k-1))
    return k,L,K,cap


def replay():
    rng=Random(382)
    cases=paths=missing=0
    for d in (2,3,4,5,6):
        for k in range(1,d+1):
            U=(1<<d)-1
            C=layer(d,k)
            for _ in range(22):
                G={x for x in sorted(C) if rng.random()<rng.uniform(.05,.95)}
                A={rng.randrange(U+1) for _ in range(rng.randrange(1,7))}
                B=closure(A)
                # Union with arbitrary combinations of retained k-roots makes a stable UC test
                # without making every root a member itself.
                B={x|y for x in B for y in closure(G)|{0}}
                E=C-G
                L=rng.randrange(k+1)
                val1,val2=exact_padding_control(d,k,B,E,L)
                paths+=val1
                missing+=val2
                cases+=1
    print("actual coupled trials, pairs, missing-high transitions:",cases,paths,missing,flush=True)
    for d,minimum_bits in [(500,200),(1000,450),(2000,1100),
                           (4096,2600),(10000,7100),(20000,15000)]:
        k,L,K,s=certify(d)
        print("d,k,L,K,guaranteed deletion floor(log2)",d,k,L,K,s.bit_length()-1,flush=True)
        assert s >= 1<<minimum_bits
    print("all checks passed")


if __name__=="__main__":
    replay()
