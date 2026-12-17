"""Note 55B. Exact spot checks of the star/graphon existence criterion.
Signature: 探微 (AI research). Python 3.10+, no dependencies.
A diagonal matrix entry describes the whole within-type square.
No finite search is used to infer that no other graphon works.
"""
from itertools import combinations, permutations, product
from collections import Counter

def graph(n, edges):
    adj = [0] * n
    for x, y in edges:
        assert 0 <= x < n and 0 <= y < n and x != y
        adj[x] |= 1 << y
        adj[y] |= 1 << x
    return tuple(adj)


def bits(mask):
    while mask:
        k = mask & -mask
        yield k.bit_length()-1
        mask ^= k


def representatives(n):
    pairs = list(combinations(range(n),2))
    rename = [[pairs.index(tuple(sorted((p[i],p[j])))) for i,j in pairs]
              for p in permutations(range(n))]
    covered = set()
    for code in range(1 << len(pairs)):
        if code in covered: continue
        pos = list(bits(code))
        covered.update(sum(1 << p[i] for i in pos) for p in rename)
        yield graph(n,[pairs[i] for i in pos])


def components(adj, left):
    while left:
        front = left & -left
        size = 0
        while front:
            x = front & -front
            front ^= x
            left ^= x
            size += 1
            front |= adj[x.bit_length()-1] & left
        yield size


def profiles(adj):
    # (number of deleted vertices, orders of surviving components)
    n = len(adj)
    return {(n - mask.bit_count(), tuple(sorted(components(adj,mask))))
            for mask in range(1 << n)}


def exponent_num(k, pro):
    # k(k+1)/C, an integer
    return min(k*(k+1)*s + sum(min(k*r, (k+1)*(r-1)) for r in parts)
               for s,parts in pro)



def matrices():
    for k in (2,3):
        pos=[(i,j) for i in range(k) for j in range(i+1)]
        for a in product(range(3),repeat=len(pos)):
            if not any(a) or min(a)==2: continue
            w=[[0]*k for _ in range(k)]
            for (i,j),val in zip(pos,a):
                w[i][j]=w[j][i]=val
            # mass of each part is 1/k, actual entry is w_ij/2
            moments=[(sum(sum(row)**p for row in w), k*(2*k)**p) for p in range(1,7)]
            yield k,w,moments

def check():
    patterns=[H for n in range(2,6) for H in representatives(n) if all(H)]
    for r in (4,5,6,7):
        # K2 plus an r-point path, crossing the small/large boundary for some p
        patterns.append(graph(r+2,[(0,1)]+[(i,i+1) for i in range(2,r+1)]))
    tests=list(matrices())
    counts=Counter()
    for H in patterns:
        n=len(H)
        edges=[(i,j) for i,j in combinations(range(n),2) if H[i]&(1<<j)]
        sizes=list(components(H,(1<<n)-1))
        pr=profiles(H)
        nums=[exponent_num(p,pr) for p in range(1,7)]
        pred=[]
        for p,num in enumerate(nums,1):
            base=sum(min(p*r,(p+1)*(r-1)) for r in sizes)
            pred.append(num==base and not min(sizes)<p+1<max(sizes))
            counts["delete-gain" if num<base else "mixed" if not pred[-1] else "yes"]+=1
        seen=[False]*6
        cache={}
        for k,w,moments in tests:
            if k not in cache:
                cache[k]=Counter(tuple(sorted(tuple(sorted((f[i],f[j]))) for i,j in edges))
                                 for f in product(range(k),repeat=n))
            top=0
            for image,mult in cache[k].items():
                for i,j in image:
                    mult*=w[i][j]
                    if mult==0:break
                top+=mult
            bottom=k**n*2**len(edges)
            for p,(a,(b,d)) in enumerate(zip(nums,moments),1):
                left=top**(p*(p+1))*d**a
                right=bottom**(p*(p+1))*b**a
                assert left<=right
                if left==right:
                    assert pred[p-1] and 0<top<bottom and 0<b<d
                    seen[p-1]=True
                    counts["equal"]+=1
                counts["tested"]+=1
        assert pred==seen
    print("patterns, graphons, predictions, counts:",len(patterns),len(tests),len(patterns)*6,dict(counts))

if __name__=="__main__":
    check()
