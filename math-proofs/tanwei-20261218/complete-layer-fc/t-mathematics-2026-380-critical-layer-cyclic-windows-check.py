#!/usr/bin/env python3
"""TV #380: exact tests for circular rank taps. Python standard library."""
from collections import defaultdict
from decimal import Decimal, localcontext
from math import comb


def choose(n, j):
    return comb(n,j) if 0 <= j <= n else 0


def threshold(d):
    n = d-1
    j,c,s = 0,1,1
    while (n-j)*c >= s:
        a = (n-j)*c-s
        j += 1
        c = c*(n-j+1)//j
        s += c
    return j+1,a


def plain_count(d,j,t):
    """Number of labelled circular d-bit words of weight j without t zeros in a row."""
    if j == 0:
        return int(t>d)
    ans = sum((-1)**r*comb(j,r)*choose(d-1-t*r,j-1)
              for r in range(min(j,(d-j)//t)+1))
    assert (d*ans)%j == 0
    return d*ans//j


def prefix_patterns(t,m,c):
    L=t+m+1
    if not 0<=c<=2**m:
        raise ValueError("bad cutoff")
    bound=2**m+c
    bits=f"{bound:0{L}b}"
    return tuple(bits[:i]+"0" for i,b in enumerate(bits) if b=="1")


def count_words(d,t,m,c):
    """Exact trace counting via prefix suffix states, d>=local window size."""
    L=t+m+1
    assert d>=L
    forbid=prefix_patterns(t,m,c)
    S=sorted(s for s in {p[:i] for p in forbid for i in range(len(p))}
             if not any(q in s for q in forbid))
    T={}
    for s in S:
        for bit in "01":
            u=s+bit
            if any(u.endswith(p) for p in forbid):
                continue
            T[s,bit]=max((r for r in S if u.endswith(r)),key=len)
    totals=[0]*(d+1)
    for s in S:
        vals={(s,0):1}
        for pos in range(d):
            nxt=defaultdict(int)
            for (a,j),v in vals.items():
                for bit in "01":
                    if (a,bit) in T:
                        nxt[T[a,bit],j+(bit=="1")]+=v
            vals=nxt
        for j in range(d+1):
            totals[j]+=vals.get((s,j),0)
    return totals


def brute(d,t,m,c):
    L=t+m+1
    bound=2**m+c
    counts=[0]*(d+1)
    maxmoments=[0]*(d+1)
    pairs=[0]*(d+1)
    for x in range(1<<d):
        j=x.bit_count()
        z=x|(x<<d)
        W=[(z>>i)&((1<<L)-1) for i in range(d)]
        hit=any(w<bound for w in W)
        # Bit direction here uses the increasing-order top bit of each local window.
        marked=sum(w<bound and (z>>(i+L))&1 for i,w in enumerate(W))
        assert (marked>0)==hit or x==0
        if not hit:
            counts[j]+=1
        maxmoments[j]+=marked
        pairs[j]+=marked*(marked-1)//2
    return counts,maxmoments,pairs


def finite_rows(n,s,k,d):
    """Sum over j>=k of j (2j-d) binom(n,j-s)."""
    q=max(0,k-s)
    if q>n:
        return 0
    c=comb(n,q)
    count=0
    for r in range(q,n+1):
        j=r+s
        count+=j*(2*j-d)*c
        c=c*(n-r)//(r+1)
    return count


def finite_certificate(d,k,t,a):
    """Returns twice the strict rank slack and a certified lower bound on the FC size."""
    A=finite_rows(d-t-1,1,k,d)
    B=(d-2*t-1)*finite_rows(d-2*t-2,2,k,d) if d>=2*t+2 else 0
    return 2*A-B-2*a, comb(d,k)-d*choose(d-t-1,k-1)+1


def exact_good_rows(d,k,G):
    s=0
    for j in range(k,d+1):
        assert (j*G[j])%d==0
        s+=j*G[j]//d*(2*j-d)
    return s


def true_extension(d,k,t):
    # Chosen positive control, no probabilistic claim.
    full=(1<<d)-1
    P={x for x in range(1,full+1)
       if x.bit_count()>=k and all(((x|(x<<d))>>i)&((1<<t)-1) for i in range(d))}
    bottom={0}|P
    A=set(bottom)
    alltags=(1<<d)-1
    A|={(alltags<<d)|x for x in range(full+1)}
    for i in range(d):
        B={x for x in range(full+1) if not ((x>>i)&1) or x in bottom}
        tag=(alltags^(1<<i))<<d
        A|={tag|x for x in B}
    s=len(A)
    f=[sum((x>>i)&1 for x in A) for i in range(d)]
    assert all(2*q<s for q in f)
    assert all((x|y) in A for x in A for y in A)
    return s,f


def replay():
    small=0
    moment=0
    for d in range(3,13):
        for t in range(1,min(5,d)):
            for m in range(0,min(3,d-t-1)+1):
                for c in range(2**m+1):
                    B,U,V=brute(d,t,m,c)
                    assert B==count_words(d,t,m,c)
                    if c==2**m:
                        assert B==[plain_count(d,j,t) for j in range(d+1)]
                        for j in range(1,d+1):
                            assert U[j]==d*choose(d-t-1,j-1)
                            assert V[j]==(d*(max(0,d-2*t-1))//2)*choose(d-2*t-2,j-2)
                            assert U[j]-V[j]<=comb(d,j)-B[j]<=U[j]
                            moment+=1
                    small+=1
    d,k,t=8,6,2
    assert exact_good_rows(d,k,[plain_count(d,j,t) for j in range(d+1)])==110<2**(d-1)
    print("Small direct-word/automatic tests",small,"exact pair moment tests",moment,flush=True)
    print("True extension",true_extension(d,k,t),flush=True)
    for d,t,bound in [(96,7,9206),(121,9,9829),(371,14,9981),(993,18,9995),
                      (1000,11,8909),(1536,19,9995),(4096,14,9281),(10000,16,9501)]:
        k,a=threshold(d)
        margin,Nlower=finite_certificate(d,k,t,a)
        N=comb(d,k)
        assert margin>0 and 10000*Nlower>bound*N
        if d<=1536:
            G=[0]*k+[plain_count(d,j,t) for j in range(k,d+1)]
            row=exact_good_rows(d,k,G)
            assert row<2**(d-1) and G[k]+1>=Nlower
        with localcontext() as ctx:
            ctx.prec=14
            print("d,k,t,Bonferroni lower ratio",d,k,t,Decimal(Nlower)/Decimal(N),flush=True)
    print("all exact checks passed")


if __name__ == "__main__":
    replay()
