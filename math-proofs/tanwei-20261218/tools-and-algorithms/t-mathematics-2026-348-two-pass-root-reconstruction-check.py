#!/usr/bin/env python3
"""TV #348: deterministic two-pass root recovery, with exact finite controls."""
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import combinations, permutations
from fractions import Fraction
from random import Random

SHAPES = ((7, 11), (7, 11, 52), (7, 11, 56, 224))

def block(labels):
    shape = SHAPES[(len(labels)-4)//2]
    return tuple(labels), tuple(tuple(sorted(x for j, x in enumerate(labels)
                                             if m >> j & 1)) for m in shape)

def view(blocks, tail=()):
    """Unordered edge tuples, without materializing the quadratic output."""
    later = [x for C, RR in blocks for x in C] + list(tail)
    pos = 0
    for C, RR in blocks:
        pos += len(C)
        for R in RR:
            for x in later[pos:]:
                yield tuple(sorted((*R, x)))

class MG:
    def __init__(self, k):
        self.k = k
        self.d = {}
        self.cancels = 0
    def put(self, key):
        if key in self.d:
            self.d[key] += 1
        elif len(self.d) < self.k:
            self.d[key] = 1
        else:
            self.cancels += 1
            for x in list(self.d):
                if self.d[x] == 1:
                    del self.d[x]
                else:
                    self.d[x] -= 1

def scale(mn):
    return 1 << (mn.bit_length()-1) if mn else 0

def record(t, e):
    # The anchor must have strictly smallest t. There is at most one record.
    x = min(range(4), key=lambda j: t[e[j]])
    R = tuple(sorted(e[j] for j in range(4) if j != x))
    q = [t[u] for u in R]
    s = scale(min(q))
    if s >= 64 and 4*t[e[x]] < s and max(q) < 8*s:
        return s, R
    return None

def identify(C, RR):
    sizes = (len(C), len(RR))
    if sizes not in ((4,2), (6,3), (8,4)):
        return False
    RS = tuple(map(set, RR))
    for P in permutations(RS):
        if all(len(P[i]&P[j]) == (2 if (i,j)==(0,1) else int(j==i+1))
               for i,j in combinations(range(len(P)),2)):
            return True
    return False

def reconstruct(n, reopen):
    """read-only stream, labels 0..n-1, callable supplying one fresh scan."""
    d = [0]*n
    for e in reopen():
        for v in e:
            d[v] += 1
    t = [max(0,min(4*n,2*a-n)) for a in d]
    T = sorted(t)
    a = {}
    s = 64
    while s <= 4*n:
        a[s] = bisect_left(T, s//4)
        s *= 2
    mg = {s:MG(32*s) for s,z in a.items() if 128*z >= s}
    for e in reopen():
        u = record(t,e)
        if u is not None and u[0] in mg:
            s, R = u
            mg[s].put(R)
    # Sum capacity and final occupied counters, no pair table.
    peak_count = sum(len(h.d) for h in mg.values())
    chosen = {R for s,h in mg.items() for R,c in h.d.items() if 2*c >= a[s]}
    # Connected components of the triple co-occurrence graph.
    p = list(range(n))
    def root(a):
        while a!=p[a]:
            p[a]=p[p[a]]
            a=p[a]
        return a
    for R in sorted(chosen):
        a0=root(R[0])
        for v in R[1:]:
            p[root(v)] = a0
    V, K = defaultdict(list), defaultdict(list)
    for v in range(n):
        V[root(v)].append(v)
    for R in sorted(chosen):
        K[root(R[0])].append(R)
    keep, rest = [], []
    for r,C in V.items():
        RR=K[r]
        if not identify(C,RR):
            rest.extend(C)
            continue
        role=Counter(u for R in RR for u in R)
        hat=sum(Fraction(t[v]+len(C), 2*role[v]-1) for v in C)/len(C)
        keep.append((hat,tuple(C),tuple(RR)))
    keep.sort(key=lambda row: (-row[0], row[1]))
    blocks=[(C,RR) for _,C,RR in keep]
    rest.sort()
    cut=(len(rest)//4)*4
    blocks.extend(block(rest[j:j+4]) for j in range(0,cut,4))
    return blocks,tuple(rest[cut:]),(chosen,t,a,mg,peak_count)

def mixed(n, seed):
    rng=Random(seed)
    P=list(range(n));rng.shuffle(P)
    B=[]; k=0
    while n-k>=4:
        b=rng.choice([x for x in (4,6,8) if x<=n-k])
        B.append(block(P[k:k+b]));k+=b
    return B,tuple(P[k:])

def test(name, n, B, tail, G, seed):
    stream=sorted(G)
    Random(seed).shuffle(stream)
    state=[0]
    def open_new():
        state[0]+=1
        return iter(stream) if state[0]%2 else reversed(stream)
    out,lo,S=reconstruct(n,open_new)
    assert state[0]==2 and len(lo)<=3
    assert sorted([x for C,_ in out for x in C]+list(lo))==list(range(n))
    assert all(identify(C,RR) for C,RR in out)
    H=set(view(out,lo)); M=set(view(B,tail))
    CC,t,a,mg,occ=S
    f, N = Counter(), Counter()
    for e in G:
        z=record(t,e)
        if z is not None:
            s,R=z
            f[s,R]+=1
            N[s]+=1
    assert all(z<=a[s] for (s,R),z in f.items())
    for (s,R),z in f.items():
        if s in mg:
            c=mg[s].d.get(R,0)
            assert 0<=z-c<=mg[s].cancels<=N[s]//(mg[s].k+1)
            assert (R in CC)==(2*c>=a[s])
    good=sum(R in CC for _,RR in B for R in RR)
    fake=len(CC)-good
    dist=len(G^H)
    budget=sum(h.k for h in mg.values())
    assert budget<=256*n and len(CC)<=occ<=budget
    print(name, 'n',n,'input edits',len(G^M),'recovery edits',dist,
          'true/fake roots',good,fake,'occupied/cap',occ,budget,
          'MG decreases',sum(h.cancels for h in mg.values()))
    return dist,good,fake

def suite():
    small=MG(3)
    trace=[0,1,2,3,1,1,4,1,6,5,3,1,0,2,6,1,2,1]
    for x in trace: small.put(x)
    assert small.cancels==3
    for x,z in Counter(trace).items():
        assert 0<=z-small.d.get(x,0)<=small.cancels
    for n, seed, kind in [(0,0,'empty'),(76,41,'short'),(300,42,'exact'),
                          (583,13,'deletions'),(748,15,'mixed noisy'),
                          (808,23,'dense fake root'),(1200,29,'two scale flood')]:
        B,tail=mixed(n,seed)
        M=set(view(B,tail)); G=set(M)
        rng=Random(seed+1)
        if kind in ('deletions','mixed noisy'):
            G.difference_update(rng.sample(sorted(G), min(len(G),n)))
        if kind=='mixed noisy':
            for i in range(n):
                G.add(tuple(sorted(rng.sample(range(n),4))))
        if kind=='dense fake root':
            R=tuple(sorted(next(v for v in B[j][0] if sum(v in Q for Q in B[j][1])==1)
                           for j in (0,2,4)))
            for C,_ in B[-36:]:
                for x in C:
                    G.add(tuple(sorted((*R,x))))
        if kind=='two scale flood':
            # Highly repetitive near-tail labels and many distinct keys.
            Z=[y for C,_ in B[-48:] for y in C]
            for _ in range(4*n):
                x=rng.choice(Z[-32:])
                R=rng.sample(Z[:-32],3)
                G.add(tuple(sorted((*R,x))))
        dist,good,fake=test(kind,n,B,tail,G,seed)
        if n>=300: assert good>0
        if n>=300 and kind!='two scale flood': assert dist<=32*n
        if kind=='two scale flood': assert dist>=n*n//5
        if kind=='dense fake root': assert fake>=1
    m=4
    G=[]
    for p in permutations(range(m)):
        B=[block((2*i,2*i+1,2*m+i,3*m+p[i])) for i in range(m)]
        B.extend(block(tuple(range(4*i,4*i+4))) for i in range(m,2*m))
        G.append((p,set(view(B))))
    for (p,E),(q,F) in combinations(G,2):
        assert len(E)==8*m*(2*m-1)
        assert len(E^F)>=8*m*sum(i!=j for i,j in zip(p,q))
    print('PASS 24 label permutations, 276 separation controls')
if __name__=='__main__': suite()
