#!/usr/bin/env python3
"""TV #356: finite controls (standard library only; no data files)."""
from fractions import Fraction as F
from itertools import product
from random import Random


def uc(f):
    return all(x | y in f for x in f for y in f)


def add_into(a, b, c):
    return all(x | y in c for x in a for y in b)


def counts_by_trace(fs):
    n = sum(map(len, fs))
    s = sum(2 * x.bit_count() - 3 for a in fs for x in a)
    m = (len(fs) - 1).bit_length()
    d = sum((m - 2 * i.bit_count()) * len(a)
            for i, a in enumerate(fs))
    return n, s, d


def enum_small():
    block = [frozenset(k for k in range(8) if i >> k & 1)
             for i in range(256)]
    fs = [a for a in block if uc(a) and (not a or 7 in a)]
    assert len(fs) > 1 and not fs[0]
    comp = [[add_into(a, b, b) for b in fs] for a in fs]
    prod = [[frozenset(x | y for x in a for y in b) for b in fs] for a in fs]
    groups = [tuple(i for i, a in enumerate(fs) if comp[i][j] and a <= b)
              for j, b in enumerate(fs)]
    tests = [0, 0, 0]
    tight = [0, 0, 0]

    def score(m, row):
        n, s, d = counts_by_trace(tuple(fs[i] for i in row))
        assert n and 18*d <= 21*s + 7*n, (m, row, n, s, d)
        tests[m] += 1
        tight[m] += 18*d == 21*s + 7*n

    for c, top in enumerate(fs):
        if not top:
            continue
        for a in groups[c]:
            score(1, (a, c))
        for b, d in product(groups[c], repeat=2):
            if not prod[b][d] <= top:
                continue
            lows = (0,) if not (b and d) else (
                a for a in groups[c]
                if comp[a][b] and comp[a][d] and fs[a] <= fs[b] & fs[d])
            for a in lows:
                score(2, (a, b, d, c))
    assert min(tight[1:]) > 0
    print('Exact R-stable tests checked, m=1,2:', tests[1:],
          '; equality in affine bound:', tight[1:])
    return tests, tight


def stab(a, gens):
    return all(x | g in a for x in a for g in gens)


def closure(rows, gens):
    a = set(rows)
    while True:
        b = a | {x | y for x in a for y in a} | {x | g for x in a for g in gens}
        if a == b:
            return a
        a = b


def exchange(a, roots, s, m):
    n = len(a)
    for t in roots:
        out = {}
        for y in (1 << i for i in range(s, s + m)):
            for x in a:
                if not (x & y) and x | y not in a:
                    z = x | y | t
                    assert (z in a and z & ~t not in a and x & t != t)
                    assert (z, x & t) not in out
                    out[z, x & t] = (x,y)
        h = sum((z & t) == t and z & ~t not in a for z in a)
        assert len(out) <= ((1 << t.bit_count()) - 1)*h
        assert sum(m - 2*(x >> s).bit_count() for x in a) <= (
            (1 << t.bit_count()) - 1)*n


def stabilization():
    rng = Random(356)
    restab = 0
    for s, roots in ((3, (7,)), (4, (3, 6, 13)), (5, (3, 8, 21))):
        for m in range(1, 5):
            gs = tuple(t | (1 << y) for t in roots for y in range(s, s+m))
            starts = [{0}, {0, 1}, {1 << s}, {1,1 << (s + m - 1)}]
            starts += [set(rng.sample(range(1 << (s+m)), k))
                       for k in range(1, 7) for _ in range(5)]
            for x in starts:
                a = closure(x, gs)
                exc = {z for z in a if z >> s == 0}
                b = a | closure(exc, roots)
                expanded = closure(a, roots)
                assert uc(b) and stab(b, gs) and stab(b, roots) and b == expanded
                if b != a:
                    restab += 1
                    assert exc and len(a) >= (1 << m)-1
                    assert len(b) - len(a) <= 1 << s
                def norm(a, i):
                    return F(sum(2*((z >> i) & 1) - 1 for z in a), len(a))
                assert all(abs(norm(a, i)-norm(b, i)) <= F(1 << (s+1), (1 << m)-1)
                           for i in range(s+m))
                exchange(a, roots, s, m)
    assert restab > 0
    print('Actual stabilization changed', restab, 'test families; exchange injection passed.')


def triple_controls():
    for m in range(1, 9):
        j = tuple(frozenset((0,1,7)) for _ in range(1 << m))
        k = tuple(frozenset((7,)) if i & 1 else frozenset(range(8))
                  for i in range(1 << m))
        for fs, u, p in [(j, F(-1,9), 0), (k, F(1,9), F(7,9))]:
            a = {x | (i << 3) for i,f in enumerate(fs) for x in f}
            gs = [7 | (8 << i) for i in range(m)]
            assert uc(a) and stab(a, gs) and stab(a, (7,))
            n, s, d = counts_by_trace(fs)
            assert F(s,3*n) == u and F(d,n) == p
        t = F(m, 2*m + 7)
        assert (1-2*t)*F(1,9) == t*F(7,9)/m == F(7, 18*m+63)
    p3 = 1 + 3*(F(13,18)/2 + F(5,18)/4) + 3*(F(4,9)/4+F(5,9)/8)
    cs = (-1, F(5,18), F(14,9), p3)
    assert cs == tuple(-1 + F(23,18)*i for i in range(4))
    assert cs[0] + F(23,18)*F(3,2) == F(11,12)
    assert F(11,12) + F(23,12) == F(17,6)
    assert all(r <= j-1 + F(2)**(r-j) for r in range(36) for j in range(9))
    print('Explicit lower witness gamma=7/18; dual upper line 11/12+(23/12)u.')


if __name__ == '__main__':
    enum_small()
    stabilization()
    triple_controls()
