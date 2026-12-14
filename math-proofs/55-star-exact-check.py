"""Exact finite checks for note 55. Python 3.10+, standard library only.
This does NOT prove the universal theorem. All hom counts use simple undirected graphs;
vertices may coincide under a homomorphism. No numerical logarithms or optimization.
"""
from itertools import combinations, permutations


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


def hom(H,T):
    # Complete self-contained count by assigning high-degree vertices first.
    order = sorted(range(len(H)), key=lambda i:-H[i].bit_count())
    def visit(j, possible):
        if j == len(order): return 1
        u = order[j]
        total = 0
        for z in bits(possible[u]):
            q = possible.copy()
            for v in bits(H[u]):
                q[v] &= T[z]
            total += visit(j+1,q)
        return total
    return visit(0,[(1 << len(T))-1]*len(H))


def check():
    reps = [g for n in range(1,6) for g in representatives(n)]
    assert len(reps) == 52
    patterns = [H for H in reps if any(H)]
    assert len(patterns) == 47
    comparisons = 0
    for H in patterns:
        pr = profiles(H)
        nums = [exponent_num(k,pr) for k in range(1,7)]
        for T in reps:
            n = len(T)
            cnt = hom(H,T)
            for k,a in enumerate(nums,1):
                star = sum(b.bit_count()**k for b in T)
                if k <= 3:
                    assert star == hom(graph(k+1,[(0,i) for i in range(1,k+1)]),T)
                d = k*(k+1)
                assert a>0 and cnt**d * n**((k+1)*a) <= star**a * n**(len(H)*d)
                comparisons += 1
    print("patterns, targets, integer comparisons:",len(patterns),len(reps),comparisons)
    H = graph(11,[(0,i) for i in range(1,11)]+[(i,i+1) for i in range(1,11,2)])
    assert exponent_num(2,profiles(H)) == 21
    def deficiency(mask,k):
        nb=0
        for i in bits(mask): nb |= H[i]
        return mask.bit_count()-k*nb.bit_count()
    assert max(deficiency(x,2)for x in range(1<<11))==0
    print("K1 joined to 5 K2: 6/C=21, C=2/7, delta_2=0")
    for k in range(1,9):
        for B in (2,3,5):
            a,b,c,t = B,B**(k*k+1),B**(k*k),B**(k+1)
            n=a+b+c*t
            star = a*(n-1)**k+b*(a+b-1)**k+c*t*(a+c-1)**k
            scale = B**(k*(k+1))
            assert n**(k+1) <= 3*2**k*star*scale
            assert star*scale <= (1+2**(k+1))*n**(k+1)
    print("universal target degree moments: 24 exact checks")


if __name__ == '__main__':
    check()
