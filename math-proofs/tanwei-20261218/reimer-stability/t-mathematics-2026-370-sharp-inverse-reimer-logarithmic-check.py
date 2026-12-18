#!/usr/bin/env python3
"""Replay finite controls for Tanwei #370. Only Python's standard library."""
from fractions import Fraction
from itertools import combinations
from math import log2

def nonempty_uc(n):
    rows = range(1 << n)
    for mask in range(1, 1 << (1 << n)):
        A = frozenset(x for x in rows if mask >> x & 1)
        if all((x | y) in A for x, y in combinations(A, 2)):
            yield A

def rise(A, order):
    image = {x: x for x in A}
    for i in order:
        z = 1 << i
        cur = set(image.values())
        image = {x: (y | z if y | z not in cur else y) for x, y in image.items()}
        assert len(set(image.values())) == len(A)
    return image

def is_up(A, n):
    return all(x | (1 << i) in A for x in A for i in range(n))

def sw(x):
    return x.bit_count()

def pow2_le(L, R, exp):
    return L <= (R << exp) if exp >= 0 else (L << -exp) <= R

def interval(x, z):
    assert x & z == x
    d = x ^ z
    s = d
    while True:
        yield x | s
        if s == 0: return
        s = (s - 1) & d

def check(A, n, K):
    I = ((1 << n) - 1) ^ K
    d, k = sw(I), sw(K)
    M = 1 << d
    cube = {t for t in range(1 << n) if not (t & K)}
    U = A & cube
    D = cube - U
    h = len(D)
    Aplus = A - U
    order = sorted(range(n), key=lambda i: (K >> i & 1, i))
    image = rise(A, order)
    Q = set(image.values())
    Qplus = {image[x] for x in Aplus}
    assert image.keys() == A
    alone = rise(Aplus, order)
    assert all(image[x] == z for x,z in alone.items())
    assert is_up(Q, n) and is_up(Qplus, n)
    seen_full = set()
    seen_projected = set()
    for x, z in image.items():
        full = set(interval(x, z))
        assert not (full & seen_full)
        seen_full |= full
        assert all((y & x) == y for y in A if y & z == y)
        if z & K == K:
            p = set(interval(x & I, z & I))
            assert not (seen_projected & p)
            seen_projected |= p
            p.remove(x & I)
            assert p <= D
    Top = {x for x in Aplus if image[x] & K == K}
    E = {image[x] for x in Aplus - Top}
    a, b = len(Top), len(E)
    assert h + a + b == len(A ^ cube)
    assert b <= sum((z & K) != K for z in Q)
    proj = {image[x] & I for x in Top}
    assert len(proj) == a
    assert all(x | (1 << i) in proj for x in proj for i in range(n) if I >> i & 1)
    if h:
        sd = sum(map(sw, D))
        assert all(sum(x ^ (1 << i) in U for i in range(n) if x >> i & 1) <= 1
                   for x in D)
        assert pow2_le(M**h, h**h, 2*h + d*h - 2*sd)
    if a:
        sr = sum(map(sw, proj))
        assert pow2_le(M**a, a**a, 2*sr - d*a)
        free_moves = [sw((image[x] ^ x) & I) for x in Top]
        assert sum((1 << t) - 1 for t in free_moves) <= h
        assert pow2_le(a**a, (a+h)**a, -sum(free_moves))
    if b:
        sb = sum(map(sw, E))
        assert all(sum(z | (1 << i) not in E for i in range(n) if not (z >> i & 1)) <= 1
                   for z in E)
        assert pow2_le(M**b, b**b, 2*sb - b*(d+2*k-2))
        rx = [sw(image[x]) - sw(x) - k for x in Aplus - Top]
        assert pow2_le(b**b, sum(1 << max(r, 0) for r in rx)**b, -sum(rx))
    # Entropic slack identity; this finite control has no near-extremal assumption.
    step = [sw(z)-sw(x) for x,z in image.items()]
    v = len(A)
    assert sum(1 << t for t in step) <= (1 << n)
    assert sum(map(sw, Q)) - sum(step) == sum(map(sw, A))

for n in range(1,5):
    count = 0
    for A in nonempty_uc(n):
        count += 1
        for K in range(1 << n):
            check(A,n,K)
    print("dimension", n, "families", count, "split checks", count*(1<<n))

for j in range(4,11):
    M = 1 << j
    A = (set(range(M)) - {1}) | {(M << 1)-1}
    assert all(x | y in A for x,y in combinations(A,2))
    eta = Fraction(sum(map(sw,A)),M)-Fraction(j,2)
    delta = Fraction(min(len(A ^ {t for t in range(2*M) if t & ~J == 0})
                         for J in range(2*M)), M)
    assert eta == Fraction(j,M) and delta == Fraction(2,M)
for j in (8,16,32,128,512,2048):
    print("sharpness", j, "normalized ratio", 2*(j-log2(j))/j)
print("PASS")
