"""Exact standard-library replay. Mathematical proofs are in the two notes."""
from collections import deque
from itertools import combinations, permutations, product
from random import Random


class Lin:
    def __init__(self, seq=()):
        self.b = {}
        for v in seq:
            self.add(v)
    def reduce(self,v):
        while v and v.bit_length() in self.b:
            v ^= self.b[v.bit_length()]
        return v
    def add(self,v):
        v=self.reduce(v)
        if v:
            self.b[v.bit_length()] = v
    def contains(self,v):
        return self.reduce(v)==0


def good(seq):
    seq=tuple(seq)
    return len(Lin(seq).b)==len(seq)


def weights(basis):
    coeff={0:0}
    for i,c in enumerate(basis):
        coeff.update({x^c:y^(1<<i) for x,y in tuple(coeff.items())})
    return coeff


def direct_one(a,delta,c,i):
    n=len(a); others=[j for j in range(n) if j!=i]
    for s in range(2):
        C=list(c);C[i]=a[i]^(delta if s else 0)
        if not good(C):
            continue
        for m in range(1<<len(others)):
            X=list(a);Y=list(a)
            X[i]^=(delta if not s else 0);Y[i]=c[i]
            for k,j in enumerate(others):
                if (m>>k)&1:X[j]^=delta
                else:Y[j]^=delta
            if good(X) and good(Y):return True
    return False


def hamming_hist(a,delta,c):
    n=len(a)
    hist=[0]*(n+1)
    for choice in product(range(3),repeat=n):
        A=[(u,u^delta,v)[j] for u,v,j in zip(a,c,choice)]
        if not good(A):continue
        remain=[tuple(v for k,v in enumerate((u,u^delta,w)) if k!=j) for u,w,j in zip(a,c,choice)]
        for assign in product(range(2),repeat=n):
            if good(row[k] for row,k in zip(remain,assign)) and good(row[k^1] for row,k in zip(remain,assign)):
                hist[sum(j!=2 for j in choice)]+=1
    return tuple(hist)


def check318():
    a0s=tuple(tuple(v^(4 if x else 0) for v,x in zip(pi,m))
      for pi in permutations((1,2,3)) for m in product(range(2),repeat=3))
    anchors=[C for C in product(range(1,8),repeat=3) if good(C)]
    exact=tripleok=0
    for a in a0s:
        for c in anchors:
            coeff=weights(c)
            for i in range(3):
                md=bool(coeff[4]&(1<<i))
                ma=bool(coeff[a[i]]&(1<<i))
                matched=c[i] in (a[i],a[i]^4)
                predicted=not md if matched else (ma or md)
                assert predicted==direct_one(a,4,c,i)
                exact+=1
            if all(good((u,u^4,v)) for u,v in zip(a,c)):
                assert any(direct_one(a,4,c,i) for i in range(3))
                tripleok+=1
    print(f"#318 rank-3 exhaustive: {exact:,} anchored slot tests, {tripleok:,} genuine Rota inputs.")
    rng=Random(318)
    for n in (4,5,6,7):
        delta=1<<(n-1)
        a=tuple([1,2,3]+[1<<j for j in range(2,n-1)])
        mismatches=0
        for k in range(150):
            c=[]
            while len(c)<n:
                v=rng.randrange(1,1<<n)
                if good((*c,v)):c.append(v)
            coeff=weights(c)
            for i in range(n):
                md=bool(coeff[delta]&(1<<i))
                ma=bool(coeff[a[i]]&(1<<i))
                matched=c[i] in (a[i],a[i]^delta)
                predicted=False if i>=3 else (not md if matched else (ma or md))
                assert predicted==direct_one(a,delta,c,i)
                mismatches+=1
        print(f"#318 rank {n}: {mismatches:,} seeded slot tests.")
    a=(1,2,3,4,8); b=tuple(u^16 for u in a)
    anchors=(
        (2,8,5,1,17), (13,3,4,2,18), (8,7,10,12,28)
    )
    assert all(good(row) for row in zip(a,b,*anchors)) and all(map(good,anchors))
    hists=[hamming_hist(a,16,C) for C in anchors]
    assert hists==[(0,0,16,48,16,16),(0,0,16,48,16,16),(0,0,96,160,192,32)]
    print("#318 exact rank-5 three-anchor histograms:",hists)


def family(r):
    t=2*r-1; n=3*r-1
    e=tuple(1<<i for i in range(n))
    delta=e[n-2]^e[n-1]
    a=[e[(j-1)%t]^e[(j-2)%t] for j in range(t)]
    a+=[e[t-2]]
    a += list(e[t:n-2])
    a += [e[n-2]^e[n-3]]
    assert len(a)==n
    return t,n,e,delta,tuple(a)


def full_input(a,delta,e):
    n=len(e); rows=[[u,u^delta,v] for u,v in zip(a,e)]
    ranks=[Lin(row) for row in rows]
    assert all(len(L.b)==3 for L in ranks)
    for k in range(n-3):
        col=Lin()
        for row,L in zip(rows,ranks):
            x=next(v for v in e if not L.contains(v))
            y=next(v for v in e if not col.contains(v))
            z=x if not col.contains(x) else (y if not L.contains(y) else x^y)
            assert not L.contains(z) and not col.contains(z)
            L.add(z); col.add(z); row.append(z)
    assert all(good(row) for row in rows)
    assert all(good(C) for C in list(zip(*rows))[2:])
    return rows


def shortest_active_cycle(a,delta,t):
    n=len(a)
    adj=tuple(tuple(j for j in range(n) if ((a[j]|delta)>>i)&1) for i in range(n))
    mins=[]
    for i in range(t):
        Q=deque([(i,0)]);seen={i}
        while Q:
            v,s=Q.popleft()
            if i in adj[v]:
                mins.append(s+1);break
            for w in adj[v]:
                if w not in seen:seen.add(w);Q.append((w,s+1))
    return min(mins)


def check319():
    for r in (3,4,5,6,8,12,25,50):
        t,n,e,delta,a=family(r)
        rows=full_input(a,delta,e)
        assert shortest_active_cycle(a,delta,t)==r
        S=set(range(0,t,2))
        X=list(a);X[0]^=delta
        C=[(u^delta if X[i]==u else u) if i in S else e[i] for i,u in enumerate(a)]
        Y=[e[i] if i in S else (u^delta if X[i]==u else u) for i,u in enumerate(a)]
        assert all(good(col) for col in (X,Y,C))
        assert all(sorted(col)==sorted(row[:3]) for col,row in zip(zip(X,Y,C),rows))
        assert sum(u!=v for u,v in zip(e,C))==r
        tested=0
        if r<=5:
            for k in range(1,r):
                for S0 in combinations(range(n),k):
                    if all(i>=t for i in S0):continue
                    coords=sum(1<<i for i in S0)
                    for b in product(range(2),repeat=k):
                        assert not good((a[i]^(delta if v else 0))&coords for i,v in zip(S0,b))
                        tested+=1
        print(f"#319 radius {r}, rank {n}: full input, reachability lower bound, exact repair checked; {tested:,} replacement minors explicitly excluded.")


if __name__=='__main__':
    check318()
    check319()
