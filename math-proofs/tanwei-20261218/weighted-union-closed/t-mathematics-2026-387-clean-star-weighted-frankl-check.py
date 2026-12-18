#!/usr/bin/env python3
"""#387 replay: star-deletion transport, sorted local bounds, and controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
from random import Random

def subs(xs):
    xs = tuple(xs)
    for k in range(len(xs) + 1):
        for S in combinations(xs, k):
            yield frozenset(S)

def packed(S):
    return sum(1 << i for i in S)

def stars_from_edges(n, edges):
    return [frozenset(i for i, e in enumerate(edges) if v in e) for v in range(n)]

def C_by_unions(stars, m):
    F0 = {0}
    for st in stars:
        S = packed(st)
        F0 |= {X | S for X in F0}
    return {(1 << m) - 1 - X for X in F0}

def C_by_traces(n, edges):
    bits = [packed(e) for e in edges]
    return {packed(i for i, b in enumerate(bits) if V & b == b) for V in range(1 << n)}

def clean_indices(stars):
    return [v for v, S in enumerate(stars) if all(v == w or len(S & T) <= 1
                                                for w, T in enumerate(stars))]

def coeff_vector(values):
    c = [F(1)]
    for a in values:
        c.append(F(0))
        for i in range(len(c) - 1, 0, -1):
            c[i] += a * c[i - 1]
    return c

def local_forced(a, T, P, lam):
    p = len(P)
    return (sum(lam[e] for e in P) * prod(a[e] for e in P)
            * sum(h / (p+j) for j, h in enumerate(coeff_vector(a[e] for e in T-P))))

def uniform_sorted(a, T):
    order = sorted(T, key=lambda e: a[e], reverse=True)
    lam = {e: 1 for e in T}
    return max((local_forced(a, T, frozenset(order[:p]), lam)
                for p in range(1, len(order)+1)), default=F(0))

def audit(n, edges, a, lambdas, require_certificate=True, verify_trace=True):
    m = len(edges)
    stars = stars_from_edges(n, edges)
    good = clean_indices(stars)
    assert all(v in good for v in lambdas)
    assert all(set(lam) == set(stars[v]) and all(z >= 0 for z in lam.values())
               for v, lam in lambdas.items())
    c = [sum(lambdas[v].get(e,0) for v in lambdas) for e in range(m)]
    assert min(c) > 0
    C = C_by_unions(stars,m)
    if verify_trace:
        assert C == C_by_traces(n,edges)
    ws = {H: prod(a[e] for e in range(m) if H >> e & 1) for H in C}
    bad = {(K,f) for K in C for f in range(m)
           if not K >> f & 1 and (K | (1 << f)) not in C}
    acc = defaultdict(F)
    true_by_v = defaultdict(F)
    total_src = F(0)
    D = [F(0)] * m
    routes = 0
    for Y in C:
        for e in range(m):
            if not Y >> e & 1 or (Y ^ (1 << e)) in C:
                continue
            total_src += c[e]*ws[Y]
            D[e] += ws[Y]
            for v, lam in lambdas.items():
                if not lam.get(e,0):
                    continue
                st = stars[v]
                S = {f for f in st if Y >> f & 1}
                assert e in S and len(S) >= 2
                K = Y ^ packed(S)
                assert K in C
                uv = set().union(*(set(edges[f]) for f in range(m) if K >> f & 1))
                P = {f for f in st if set(edges[f]) - {v} <= uv}
                assert e in P and P <= S
                sent = lam[e]*ws[Y]/(len(S)-1)
                for f in S-{e}:
                    assert (K,f) in bad
                    acc[K,f] += sent
                    true_by_v[K,f,v] += sent
                    routes += 1
    assert sum(acc.values()) == total_src
    for (K,f,v), value in true_by_v.items():
        uv = set().union(*(set(edges[h]) for h in range(m) if K >> h & 1))
        P = frozenset(h for h in stars[v] - {f} if set(edges[h]) - {v} <= uv)
        assert P and value <= ws[K]*a[f]*local_forced(a, stars[v]-{f}, P, lambdas[v])
    for K,f in bad:
        D[f] -= a[f]*ws[K]
    assert D == [sum((ws[H] if H>>f&1 else -a[f]*ws[H]) for H in C) for f in range(m)]
    b = {}
    for v, lam in lambdas.items():
        for f in stars[v]:
            T = stars[v]-{f}
            b[v,f] = max((local_forced(a, T, P, lam) for P in subs(T) if P), default=F(0))
    cert = all(sum(b.get((v,f),0) for v in lambdas) <= c[f] for f in range(m))
    if require_certificate:
        assert cert
    if cert:
        for (K,f), got in acc.items():
            assert got <= c[f]*a[f]*ws[K]
        assert sum(c[f]*D[f] for f in range(m)) <= 0
    return D, cert, routes, len(C)

def make_lambda(stars, V):
    return {v:{e:1 for e in stars[v]} for v in V}

r = Random(387)
local_count = 0
for d in range(2,11):
    for rep in range(20):
        a = [F(r.randrange(1,13), 12) for _ in range(d-1)]
        T = frozenset(range(len(a)))
        assert uniform_sorted(a,T) == max(local_forced(a,T,P,{e:1 for e in T})
                                          for P in subs(T) if P)
        local_count += 1

audits = routes = 0
def check(n, edges, a, V=None, lam=None):
    global audits, routes
    s = stars_from_edges(n,edges)
    if lam is None:
        lam = make_lambda(s, clean_indices(s) if V is None else V)
    D, cert, k, nC = audit(n,edges,a,lam)
    audits += 1
    routes += k
    return D, nC

for n in range(2,5):
    for E in subs(combinations(range(n),2)):
        if not E:
            continue
        E = sorted(E)
        d = max(map(len,stars_from_edges(n,E)))
        # For d=3, 7/10 is strictly below sqrt(3)-1.
        top = {1:F(1), 2:F(1), 3:F(7,10)}[d]
        check(n,E,[top*F(r.randrange(1,9),8) for _ in E])
for rep in range(90):
    n = r.randrange(4,9)
    pool = [e for k in (2,3) for e in combinations(range(n),k)]
    r.shuffle(pool)
    E = []
    for e in pool:
        if r.randrange(4) == 0 and all(len(set(e)&set(f)) <= 1 for f in E):
            E.append(e)
    if not E:
        continue
    d = max(map(len,stars_from_edges(n,E)))
    # Dense enough to exercise the route, conservative rational cap.
    top = {1:F(1),2:F(1),3:F(7,10),4:F(7,12),5:F(49,100),6:F(5,12)}.get(d,F(1,d))
    assert d<=1 or (1+top)**(d-1) <= d
    check(n,E,[top*F(r.randrange(3,9),8) for _ in E])

# The rank-three Fano incidence system, independent of ordinary graphs.
fano = [tuple((i+j)%7 for j in (0,1,3)) for i in range(7)]
for k in range(24):
    check(7,fano,[F(r.randrange(3,9),11) for _ in fano])
# Dirty (0,1) are not used; the stars at (2,3,4) are clean and cover.
dirty = [(0,1,2),(0,1,3),(2,3,4),(4,5)]
assert clean_indices(stars_from_edges(6,dirty)) == [2,3,4,5]
check(6,dirty,[F(1),F(2,3),F(4,7),F(1)],V=[2,3,4])

# Every single fixed coordinate fails over C5 for every allowed positive inverse-odds cap.
n = 5
E = [(i,(i+1)%n) for i in range(n)]
for t in [F(1),F(7,10),F(1,10),F(1,100)]:
    u = t*t/8
    for e in range(5):
        a = [t if (i-e)%5 in (0,1,4) else u for i in range(5)]
        D,nC = check(5,E,a)
        assert nC == 17
        assert D[e]/a[e] == t*t-2*u-u*u*(1+2*t-t*t) > 0
        assert sum(D) <= 0

# Allocation test at active 105 edges: evaluate local capacities without full traces.
N = 7
Ts = list(combinations(range(N),3))
EE = [(N+j,v) for j,T in enumerate(Ts) for v in T]
st = stars_from_edges(N+len(Ts),EE)
a = [F(9,10) if v==min(Ts[u-N]) else F(1,5) for u,v in EE]
V0 = range(N,N+len(Ts))
assert len(EE)==105 and max(map(len, st))==15
assert all(v in clean_indices(st) for v in V0)
for f,(v,w) in enumerate(EE):
    assert v in V0 and w not in V0
    assert uniform_sorted(a,st[v]-{f}) <= F(99,100)
# Small related incidence example with truly unequal positive allocation.
Es = [(N+j,v) for j,T in enumerate(Ts[:3]) for v in T]
st2 = stars_from_edges(N+3,Es)
aw = [F(9,10) if v==min(Ts[u-N]) else F(1,5) for u,v in Es]
lam = {u:{f:F(1000 + f) for f in st2[u]} for u in range(N,N+3)}
check(N+3,Es,aw,lam=lam)

# Balanced double star: actual common degree-weighted sum can fail; leaf coordinates still work.
double_tests=0
for r0 in range(1,6):
    E = [(0,1)] + [(0,i+2) for i in range(r0)] + [(1,i+r0+2) for i in range(r0)]
    for t in [F(1,5),F(1,2),F(8,9),F(1)]:
        D,cert,k,nC = audit(2*r0+2,E,[t]*len(E),
                           make_lambda(stars_from_edges(2*r0+2,E),range(2*r0+2)),
                           require_certificate=False)
        b = (1+t)**r0-1
        assert D[0] == t*b*b and all(z == -t*b for z in D[1:])
        assert sum(D) == t*b*(b-2*r0)
        double_tests +=1

print(f"{audits} positive exact closure/transport instances, {routes} routed positive-boundary contributions")
print(f"{local_count} sorted vs full local maxima; 105-edge sparse-capacity example")
print(f"{double_tests} double-star sign controls; C5 gives all 5 fixed witness failures at every cap")
