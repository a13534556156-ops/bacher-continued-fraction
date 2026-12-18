#!/usr/bin/env python3
"""#395 exact replay, Python >=3.9, stdlib only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod

V=(0,0,1,1,2,2)
E=tuple(product((0,1),(2,3),(4,5)))
PASCH=tuple(e for e in E if sum(e)%2==0)
PARITY=tuple(a for a in product((0,1),repeat=3) if sum(a)%2==0)

def shadow(h):
    return {pair for e in h for pair in combinations(e,2)}

def rank2(h):
    basis={}
    for e in h:
        x=sum(1<<v for v in e)
        while x:
            k=x.bit_length()
            if k not in basis:
                basis[k]=x
                break
            x^=basis[k]
    return len(basis)

def project(a,e):
    return tuple(a[i] for i in e)

def type_mass(counts,p):
    n=sum(counts)
    return Q(factorial(n),prod(factorial(x) for x in counts))*prod(
        w**k for w,k in zip(p,counts))

def counts(h,n=4):
    good=[s for s in product((0,1),repeat=6)
          if all(sum(project(s,e))%2==0 for e in h)]
    target=Counter({x:n//4 for x in PARITY})
    return sum(all(Counter(project(s,e) for s in words)==target for e in h)
               for words in product(good,repeat=n))

assert len(PASCH)==4 and len(E)==8 and shadow(PASCH)==shadow(E)
cases=edge_checks=0
for m in range(1,256):
    h=tuple(e for i,e in enumerate(E) if (m>>i)&1)
    good=[s for s in product((0,1),repeat=6)
          if all(sum(project(s,e))%2==0 for e in h)]
    assert len(good)==2**(6-rank2(h))
    for e in h:
        law=Counter(project(s,e) for s in good)
        assert law==Counter({p:len(good)//4 for p in PARITY})
        edge_checks+=1
    cases+=1
assert (rank2(PASCH),rank2(E))==(3,4)
n=4
strings=[s for s in product((0,1),repeat=n) if sum(s)==n//2]
pair_type=Counter(product((0,1),repeat=2))
shadow_count=sum(all(Counter(zip(words[a],words[b]))==pair_type
                     for a,b in shadow(E)) for words in product(strings,repeat=6))
pasch_count,complete_count=counts(PASCH,n),counts(E,n)
assert (shadow_count,pasch_count,complete_count)==(384,48,24)
base_mass=type_mass((1,1,1,1,0,0,0,0),(Q(1,8),)*8)
assert base_mass==Q(24,8**4)
# Two consistent unary marginals need not give jointly compatible pair laws.
opposites=[s for s in product((0,1),repeat=3)
           if all(s[a]!=s[b] for a,b in combinations(range(3),2))]
assert not opposites
# Full-pattern elementary quasi-random bound is not used in the rank checks.
# Verify precise tight-cycle degree and transversal roles for a finite sweep.
cycles=0
for r in range(2,13):
    for ell in range(2,8):
        v=r*ell
        es={frozenset((i+j)%v for j in range(r)) for i in range(v)}
        assert len(es)==v
        d=Counter(x for e in es for x in e)
        assert set(d.values())=={r}
        assert all({x%r for x in e}==set(range(r)) for e in es)
        M=(2*r*r)**(r-1)
        assert 1+(v-r)*M <= M*v
        cycles+=1
print(f"cube masks={cases}, exact lifted edge laws={edge_checks}, tight cycles={cycles}")
print(f"rank Pasch/full={rank2(PASCH)}/{rank2(E)}")
print(f"k=4 graph/Pasch/full successful ordered assignments: {shadow_count}/{pasch_count}/{complete_count}")
print(f"k=4 single parity type probability: {base_mass}")
