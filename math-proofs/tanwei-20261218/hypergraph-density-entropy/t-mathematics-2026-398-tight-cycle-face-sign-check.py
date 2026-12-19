#!/usr/bin/env python3
"""#398 exact replay: tight-cycle negative face-sign coefficient and finite bound."""
from itertools import permutations, product
from collections import Counter
from fractions import Fraction as Q
from math import comb, prod

def tight(n,r):
    return [frozenset((i+j)%n for j in range(r)) for i in range(n)]

def frames(n,r):
    # E_t\{its first vertex} is its outgoing face; the incoming face is F_{t-1}.
    e=tight(n,r)
    return e,[e[i]&e[(i+1)%n] for i in range(n)]

def enumerate_color_homs(n,r):
    """Generate all color homomorphisms C_n^r -> C_n^r, not just dihedral."""
    E=tuple(tight(n,r))
    choices={}
    for b in E:
        for x in b: choices.setdefault(b-{x}, []).append(x)
    edges=set(E)
    def tail(a):
        if len(a)==n:
            y=a+a[:r-1]
            if all(frozenset(y[i:i+r]) in edges for i in range(n-r+1,n)):
                yield a
        else:
            for x in choices.get(frozenset(a[-r+1:]),()):
                yield from tail(a+(x,))
    for b in E:
        for a in permutations(sorted(b)):
            yield from tail(a)

def moment_E(n,r,c,allowed=None):
    """Expected face-sign product on a placement with distinct host identities."""
    E,F=frames(n,r)
    back={b:i for i,b in enumerate(E)}
    if allowed is None:allowed=list(range(n))
    expo=Counter()
    sign=1
    for t in allowed:
        col_to_v={c[v]:v for v in E[t]}
        if len(col_to_v)!=r or frozenset(col_to_v) not in back:return 0
        j=back[frozenset(col_to_v)]
        if j==0: sign=-sign
        for D in (F[(j-1)%n],F[j]):
            expo[frozenset(col_to_v[i] for i in D)]+=1
    return 0 if any(d%2 for d in expo.values()) else sign

counts=[]
for r,n in ((3,5),(3,6),(3,7),(3,8),(4,6),(4,7),(4,8),(4,9),(4,10),(4,12),
            (5,7),(5,9),(5,10),(6,8),(6,9),(6,12),(7,9),(8,10)):
    E,F=frames(n,r)
    assert len(set(E))==len(set(F))==n
    for i in range(n):
        assert [j for j in range(n) if len(E[j]&E[i])==r-1]==sorted(((i-1)%n,(i+1)%n))
    g=Counter()
    kept=set()
    for c in enumerate_color_homs(n,r):
        m=moment_E(n,r,c)
        g[m]+=1
        if m:kept.add(c)
    dihedral={tuple((s+a*i)%n for i in range(n)) for s in range(n) for a in (1,-1)}
    assert kept==dihedral and g[-1]==2*n and not g[1]
    counts.append((r,n,sum(g.values()),g[-1]))

# Exact proper-face deletion controls. Check every proper selected subset and several
# placements, including a bouncing color hom that fails to preserve port positions.
partial=0
for r,n in [(3,5),(3,6),(4,6),(4,8),(4,10),(6,12)]:
    E,F=frames(n,r)
    di=lambda c:all(c[(i+1)%n]==(c[i]+(c[1]-c[0]))%n for i in range(n))
    control=[tuple(range(n)),tuple((-i)%n for i in range(n))]
    a=next((c for c in enumerate_color_homs(n,r) if not di(c)),None)
    if a is not None: control.append(a)
    for mask in range(1,2**n-1):
        selected=[i for i in range(n) if (mask>>i)&1]
        bdy=[i for i in selected if not ((mask>>((i-1)%n))&1 and (mask>>((i+1)%n))&1)]
        assert bdy
        for c in control:
            assert moment_E(n,r,c,selected)==0
            partial+=1

# Independent character-sum control over every face-sign seed on the 8-cycle
# color embedding: E product of (1+V) and E product V are integer-rational.
n=8; signprod=0; wp=0; wm=0
for s in product((-1,1),repeat=n):
    vals=[(-1 if i==0 else 1)*s[(i-1)%n]*s[i] for i in range(n)]
    signprod+=prod(vals)
    wp+=prod(1+x for x in vals)
    wm+=prod(1-x for x in vals)
assert signprod==-2**n and wp==wm==0

def certified_N(n):
    delta=Q(2*n,n**n)
    threshold=(2**n-1)*comb(n,2)/(n*delta)
    N=threshold.numerator//threshold.denominator+1
    q=Q(comb(n,2),n*N)
    assert delta>(2**n-1)*q and delta>q
    return delta,N
delta,N=certified_N(8)
assert (delta,N)==(Q(1,1048576),935854081)
for n in range(5,31):certified_N(n)
print("r,n,admissible-color-maps,negative-map-count:",counts)
print("proper-subpattern checks:",partial,"independent face-sign seeds:",2**8)
print("n=8 exact negative mass and sufficient copies/color:",delta,N)
