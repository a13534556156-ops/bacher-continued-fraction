#!/usr/bin/env python3
"""TV #339: strict block path certificates, and robust-heavy width."""
from itertools import product, combinations
from fractions import Fraction as Q
from math import factorial, ceil

DATA={
    (1,1,1,1):(105,135,135,105,52,79,89,79,52),
    (1,1,1,2):(449,595,626,456,220,339,398,295),
    (1,1,2,1):(50,70,64,60,24,38,29),
    (1,2,1,2):(38,42,48,33,18,20),
    (2,1,1,2):(30,42,42,30,19,27,19),
}
def make(seq):
    E=[set() for _ in range(5)]
    s=[]
    for i,m in enumerate(seq):
        v=len(s);s.append(m);E[i].add(v);E[i+1].add(v)
    for e in E:
        k=3-sum(s[i] for i in e)
        if k:
            i=len(s);s.append(k);e.add(i)
    return tuple(tuple(sorted(e)) for e in E),tuple(s)
def charge(G,w):
    n=len(G)
    N=1<<len(w)
    c=[sum(a if x>>i&1 else -a for i,a in enumerate(w))
       -sum(int(x&g==g)-int(x&g==0) for g in G) for x in range(N)]
    OR={0:{0}}
    for s in range(1,1<<n):
        j=(s&-s).bit_length()-1
        xs=OR[s^(1<<j)]
        OR[s]=xs|{G[j]|x for x in xs}
    def projections(i,z):
        for s in range(1<<n):
            if s>>i&1: continue
            Qs={z|x for x in OR[s]}
            yield (factorial(s.bit_count())*factorial(n-1-s.bit_count())
                   * sum(max(0,c[y]) for y in Qs))
    nums=[max(sum(projections(i,z)) for z in range(N) if z&g==g)
          for i,g in enumerate(G)]
    return tuple(1+Q(k,factorial(n)) for k in nums)

def phys(E,s,w):
    P=[]
    u=[]
    at=0
    for q,z in zip(s,w):
        P.append(((1<<q)-1)<<at)
        u+=[z]*q
        at+=q
    return [sum(P[i] for i in e) for e in E],tuple(u)
def stable_stress(E,s,w,theta,K):
    import random
    G,v=phys(E,s,w)
    n=len(v); N=1<<n
    pairs=[]
    j=0
    for si in s:
        if si==2:pairs.append((j,j+1))
        j+=si
    rn=random.Random(339+n+sum(w))
    samples=[set(),set(range(N)),set(range(1,N))]
    for i in range(80):
        S=set(rn.randrange(N) for _ in range(1+i%11))
        closed={0}
        for x in (*S,*G):closed|={x|z for z in closed}
        samples.append({x|z for x in S for z in closed})
    for B in samples:
        hg=[sum(x>>j&1 and x^(1<<j) not in B for x in B) for j in range(n)]
        lg=[sum(not(x>>j&1) and x^(1<<j) not in B for x in B) for j in range(n)]
        for i,j in pairs:
            B0=(1<<i)|(1<<j)
            for y in B:
                if y&B0!=B0 or y^B0 not in B:continue
                if y^(1<<i) not in B: hg[i]-=1;lg[j]-=1
                if y^(1<<j) not in B: hg[j]-=1;lg[i]-=1
        C=sum(wi*h for wi,h in zip(v,hg));D=sum(wi*l for wi,l in zip(v,lg))
        assert min(hg+lg)>=0 and C>=theta*D
        Xt=sum(1 for T in G for x in B if x&T==T and x^T not in B)
        assert K*(C-D)>=Xt
    return len(samples)

def path_certs():
    orders={min(u,u[::-1]) for u in product((1,2),repeat=4)
            if all((a,b)!=(2,2) for a,b in zip(u,u[1:]))}
    assert orders==set(DATA)
    ret=[]; samples=0
    for path,w in DATA.items():
        E,s=make(path)
        assert len(w)==len(s) and max(s)<=2 and min(w)>0
        ds=[sum(i in e for e in E) for i in range(len(s))]
        cap=[]
        for i in range(len(s)):
            k=Q(0)
            for e in E:
                if i not in e:continue
                P=[w[j] for j in e if j!=i for p in range(s[j])]
                c=min(Q(sum(Y),(1<<h)-1) for h in range(1,len(P)+1) for Y in combinations(P,h))
                k+=c/s[i]
            cap.append(k)
        theta=min(a/b for a,b in zip(cap,w))
        assert theta>1
        rho=max(Q(d,z) for d,z in zip(ds,w))
        K=ceil(rho*theta/(theta-1))
        G,v=phys(E,s,tuple(K*z for z in w))
        C=charge(G,v)
        T=max(ceil(49*c) for c in C)
        ret.append((T,G,v))
        samples+=stable_stress(E,s,w,theta,K)
        print(path, 'theta',theta, 'rho',rho, 'scale',K,
              'repair',[str(x) for x in C], 'heavy threshold',T,flush=True)
    assert samples==415
    print('stable local certificate stress cases',samples)
    return max(x[0] for x in ret)

def cancellation_control():
    """Pair-wise H-block count against uncancelled singleton H in 3-cube."""
    n=3;N=1<<n;tiny=0;strict=0
    for bits in range(1<<N):
        F={x for x in range(N) if bits>>x&1}
        if any(x|y not in F for x in F for y in F):continue
        cc=0
        Hg=[sum(x>>j&1 and x^(1<<j) not in F for x in F) for j in range(n)]
        Lg=[sum(not(x>>j&1) and x^(1<<j) not in F for x in F) for j in range(n)]
        for y in F:
            if y&3!=3 or y^3 not in F:continue
            for j in range(2):
                if y^(1<<j) not in F:
                    Hg[j]-=1
                    Lg[1-j]-=1
                    cc+=1
        assert min(Hg+Lg)>=0
        Hb=sum(x&3==3 and x^3 not in F for x in F)
        Ht=sum(x==7 and 0 not in F for x in F)
        assert Hb<=Hg[0]+Hg[1] and Ht<=Hb+Hg[2]
        tiny+=1
        strict+=int(cc>0)
    assert tiny==122
    print('cancellation controls', tiny, 'with actual cancellations',strict)

if __name__=='__main__':
    R=path_certs()
    cancellation_control()
    T=max(41111,R)
    D=8*(T-1)+32
    print('final T,D, exceptional coefficient',T,D,Q(7*D,12),'width',2*(1+6+24+96)+1)
