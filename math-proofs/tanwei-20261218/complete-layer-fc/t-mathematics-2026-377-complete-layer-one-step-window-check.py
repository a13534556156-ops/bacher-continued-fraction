#!/usr/bin/env python3
"""Exact finite replay of the rank-capped excess-degree FC certificate."""
from fractions import Fraction as F
from math import comb
from itertools import combinations

def L(n,r):
    if r>=n:return F(0)
    return F((n-r)*comb(n,r),2*sum(comb(n,j) for j in range(r+1)))

def closed(A):
    return all(x|y in A for x,y in combinations(A,2))

def rise(B,d):
    f={x:x for x in B}
    for j in range(d):
        img=set(f.values());c=1<<j
        f={x:(z|c if z|c not in img else z) for x,z in f.items()}
    return f

def layer(E,d):
    return [sum(x.bit_count()==j for x in E) for j in range(d+1)]

def degree(x,T,d):
    return sum((x|(1<<j)) not in T for j in range(d) if not x&(1<<j))

def capped_lemma(T,d,a,r):
    if not T:return
    assert max(x.bit_count() for x in T)<=r<d-a
    layers=layer(T,d)
    E=[sum(max(0,degree(x,T,d)-a) for x in T if x.bit_count()==j)
       for j in range(r+1)]
    for j in range(r+1):
        assert (d-a-j)*layers[j]-E[j]<=(j+1)*layers[j+1]
    assert sum(E)>=2*L(d-a,r)*len(T)

grid=0
for d in range(2,4):
    M=1<<d
    for mask in range(1,1<<M):
        T={x for x in range(M) if mask>>x&1}
        r=max(x.bit_count() for x in T)
        for a in range(d-r):
            capped_lemma(T,d,a,r)
            grid+=1
print('arbitrary capped arbitrary subsets',grid)

def check(B,d,k,im):
    M=1<<d; r=k-1; U={x for x in range(M) if x.bit_count()>=k}
    if not all(x|y in B for x in B for y in U):
        return 0
    Q={z for z in range(M) if any(x&z==x for x in B)}
    P=set(im.values());T=Q-P;W=0;used=set()
    assert all(x.bit_count()<=r for x in T)
    for x,z in im.items():
        mv=z^x
        W+=mv.bit_count()
        for i in range(d):
            if mv>>i&1:
                a=z^(1<<i)
                assert a in T and a not in used and a.bit_count()<r
                used.add(a)
    assert W==len(used)
    assert W<=sum(x.bit_count()<r for x in T)
    u={x:degree(x,T,d) for x in T}
    E=sum(max(0,v-1) for v in u.values())
    b=sum(x^(1<<i) not in P for x in P for i in range(d) if x>>i&1)
    S2=sum(2*x.bit_count()-d for x in B)
    assert S2==b-2*W
    assert E>=2*L(d-1,r)*len(T)
    assert S2>=(2*L(d-1,r)-1)*len(T)
    if r:
        Tr=sum(x.bit_count()==r for x in T)
        Er=sum(max(0,v-1) for x,v in u.items() if x.bit_count()<r)
        Z=F(sum(comb(d-1,j) for j in range(r)),comb(d-1,r))
        assert S2>=Er*(1-1/(2*L(d-1,r-1)))+(d-r-Z)*Tr
        if Z<=min(r,d-r):assert S2>=0
    return 1

tests=0
for d in range(1,5):
    M=1<<d
    count=0
    for v in range(1,1<<M):
        B={x for x in range(M) if v>>x&1}
        if closed(B):
            im=rise(B,d)
            count+=sum(check(B,d,k,im) for k in range(1,d+1))
    tests+=count
    print(d,'stable tests',count)
print('tests total',tests)

for d in range(2,9):
    # Sharpness of the clipped-degree lemma: omit a fixed a-set, cut rank.
    for a in range(d):
        for r in range(d-a):
            T={x for x in range(1<<(d-a)) if x.bit_count()<=r}
            E=sum(max(0,degree(x,T,d)-a) for x in T)
            assert E==2*L(d-a,r)*len(T)

def window(d):
    n=d-1
    b=1;pref=0
    for r in range(n+1):
        pref+=b
        if (n-r)*b<pref:break
        if r<n:b=b*(n-r)//(r+1)
    # r is first failing r, so k_base=r and the sole uncertain layer k=r+1.
    exact=(pref-b)<=min(r,d-r)*b
    return r+(1 if exact else 0),r+1

print('additional resolved dimensions in [2,100]',
      [d for d in range(2,101) if window(d)[0]==window(d)[1]])
for d in (16,32,64,128,256,512,1000,10000):
    print('integer window',d,window(d))
print('PASS')
