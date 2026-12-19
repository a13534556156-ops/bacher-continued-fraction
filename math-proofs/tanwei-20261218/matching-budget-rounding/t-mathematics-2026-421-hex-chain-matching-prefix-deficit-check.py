#!/usr/bin/env python3
"""Tanwei #421. Exact stdlib-only replay; no files, SciPy or randomness from OS."""
from collections import defaultdict, deque
from fractions import Fraction as Q
from math import isqrt, lcm
from random import Random


def model(m):
    es = {}
    for row in (0, 1):
        for i in range(1, m + 1):
            es[(row, i, 0)] = ((row, 2*i-2), (row, 2*i-1))
            es[(row, i, 1)] = ((row, 2*i-1), (row, 2*i))
    for i in range(m + 1):
        es[(2, i, 0)] = ((0, 2*i), (1, 2*i))
    pi = ([(0, i, 0) for i in range(1, m+1)]
          + [(1, i, 1) for i in range(m, 0, -1)]
          + [e for i in range(1, m+1) for e in ((0, i, 1), (1, i, 0))]
          + [(2, i, 0) for i in range(m+1)])
    assert set(pi) == set(es) and len(pi) == 5*m+1
    return es, pi


def frac(x):
    m = len(x)
    z = {(row, i, s): (x[i-1] if s == 0 else 1-x[i-1])
         for row in (0, 1) for i in range(1, m+1) for s in (0, 1)}
    a = [Q(1)] + x + [Q(0)]
    z.update({(2, i, 0): a[i]-a[i+1] for i in range(m+1)})
    return z


def measure(es, pi, x):
    vals = frac(x)
    den = lcm(*(y.denominator for y in vals.values()))
    p = [int(vals[e]*den) for e in pi]
    def calculate(selected):
        d = big = 0
        for i, e in enumerate(pi):
            d += (den if e in selected else 0) - p[i]
            big = max(big, abs(d))
        return Q(big, den)
    incident = defaultdict(Q)
    assert all(0 < z < 1 for z in vals.values())
    for e, endpoints in es.items():
        for v in endpoints:
            incident[v] += vals[e]
    assert all(y == 1 for y in incident.values())
    return calculate


def adjacency(es):
    adj = defaultdict(list)
    for e, (u, v) in es.items():
        adj[u].append((v, e))
        adj[v].append((u, e))
    return adj


def basis(m, es):
    T = {e for e in es if e[0] != 1 or e[2] == 0}
    adj = adjacency({e: es[e] for e in T})
    assert len(T) == len(adj)-1
    first = (0, 0)
    reached = {first}
    q = deque([first])
    while q:
        for w, _ in adj[q.popleft()]:
            if w not in reached:
                reached.add(w)
                q.append(w)
    assert set(adj) == reached and len(reached) == 4*m+2
    occurs = defaultdict(int)
    for e in set(es) - T:
        u, v = es[e]
        q = deque([(u, [])])
        seen = {u}
        while q:
            w, path = q.popleft()
            if w == v:
                assert len(path) == 5
                for edge in path + [e]:
                    occurs[edge] += 1
                break
            for t, edge in adj[w]:
                if t not in seen:
                    seen.add(t)
                    q.append((t, path+[edge]))
        else:
            raise AssertionError("tree path")
    assert len(occurs) == len(es) and max(occurs.values()) <= 2


def all_matchings(es):
    adj = adjacency(es)
    verts = sorted(adj)
    bit = {v: 1 << i for i, v in enumerate(verts)}
    adjbits = [[(bit[w], e) for w, e in adj[v]] for v in verts]
    def walk(free, M):
        if not free:
            yield frozenset(M)
            return
        flag = free & -free
        free ^= flag
        yield from walk(free, M)
        for w, e in adjbits[flag.bit_length()-1]:
            if free & w:
                M.append(e)
                yield from walk(free ^ w, M)
                M.pop()
    yield from walk((1 << len(verts))-1, [])


def decoded(m, bits, es):
    chosen = set()
    for i, b in enumerate(bits, 1):
        for row in (0, 1):
            chosen.add((row, i, 1-b))
    padded = [1] + bits + [0]
    rises = 0
    for i, (p, q) in enumerate(zip(padded, padded[1:])):
        if p > q:
            chosen.add((2, i, 0))
        elif p < q:
            chosen.remove((0, i, 1))
            chosen.remove((1, i+1, 0))
            rises += 1
    occupied = [v for e in chosen for v in es[e]]
    assert len(occupied) == len(set(occupied))
    assert len(chosen) == 2*m+1-rises
    return chosen, rises


def batch(m, x, d, es):
    B = min(d+1, 1+isqrt(m-1))
    bounds = [(i*m)//B for i in range(B+1)]
    bits = []
    s = Q(0)
    for l, r in zip(bounds, bounds[1:]):
        t = s + sum(x[l:r])
        ones = int(t)-int(s)   # nonnegative prefix floors
        assert 0 <= ones <= r-l
        bits += [1]*ones + [0]*(r-l-ones)
        s = t
    chosen, rises = decoded(m, bits, es)
    assert rises <= d and rises <= B-1
    return chosen, max((m+B-1)//B+1, 2*rises+1)


def nearly_flat(m, p=Q(7,12)):
    return [p+Q(m+1-2*i,4*m*m) for i in range(1,m+1)]


def oracle_first(x):
    X = [Q(0)]
    for p in x:
        X.append(X[-1]+p)
    return [max(Q(t)-s, X[-1]-t) for t, s in enumerate(X)]


def small():
    exact_count = pm_count = 0
    for m in range(1,7):
        es, pi = model(m)
        basis(m, es)
        x = nearly_flat(m)
        alpha = min(min(x), 1-max(x))
        cost = measure(es, pi, x)
        low = oracle_first(x)
        pm = {}
        for M in all_matchings(es):
            exact_count += 1
            d = 2*m+1-len(M)
            D = cost(M)
            assert D >= d and (8*d+4)*D >= alpha*m
            if d == 0:
                r, = [i for i in range(m+1) if (2,i,0) in M]
                assert M == decoded(m, [1]*r + [0]*(m-r), es)[0]
                assert low[r] <= D <= max(low[r], 1)
                pm[r] = M
                pm_count += 1
        assert len(pm) == m+1
        for s in pm:
            for t in range(s+1,m+1):
                assert len(pm[s]^pm[t]) == 4*(t-s)+2
    print("enumerated", exact_count, "matchings including", pm_count, "perfect ones")


def larger():
    rng = Random(421)
    random_checks = 0
    for m in (2,3,4,5,8,17,31,64,105,200):
        es, pi = model(m)
        for _ in range(15):
            weights = [rng.randrange(1,100) for _ in range(m+1)]
            x = [Q(sum(weights[i:]),sum(weights)) for i in range(1,m+1)]
            cost = measure(es, pi, x)
            for d in sorted({0,1,2,isqrt(m),m//2,m}):
                M, upper = batch(m,x,d,es)
                assert cost(M) <= upper and 2*m+1-len(M) <= d
                random_checks += 1
    print("exact-rational upper certificates:", random_checks)
    for m in (144, 500, 1024, 4096):
        es, pi = model(m)
        # Rational lower approximation to sqrt(2), exact at denominator 10^10.
        S = 10**10
        p = 2-Q(isqrt(2*S*S),S)
        x = nearly_flat(m,p)
        first = oracle_first(x)
        base = m*p*(1-p)/(2-p)
        assert base-Q(1,16) <= min(first) <= base+Q(1,2)+Q(1,16)
        t = min(range(m+1), key=first.__getitem__)
        cost = measure(es, pi, x)
        M, _ = decoded(m,[1]*t+[0]*(m-t),es)
        assert first[t] <= cost(M) <= max(first[t],1)
        N, cert = batch(m,x,m,es)
        assert cost(N) <= cert
        print("m =",m,"perfect optimum =",float(cost(M)),
              "constructed imperfect discrepancy =",float(cost(N)),
              "missing pairs =",2*m+1-len(N))


if __name__ == "__main__":
    small()
    larger()
