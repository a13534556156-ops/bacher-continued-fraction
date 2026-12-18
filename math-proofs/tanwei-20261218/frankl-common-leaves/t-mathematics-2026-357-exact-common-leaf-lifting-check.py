#!/usr/bin/env python3
"""TV #357 finite controls, standard library only."""
from fractions import Fraction as Q
from random import Random


def uc(a):
    return all(x|y in a for x in a for y in a)


def stable(a, roots):
    return all(x|r in a for x in a for r in roots)


def signed(a, w):
    return sum(2*sum(w[i] for i in range(len(w)) if x>>i&1)-1 for x in a)


def fibre_tests(w, roots):
    s = len(w)
    U = range(1<<s)
    eta = 1
    count = tight = no_empty = 0
    for mask in range(1,1<<len(U)):
        a = {x for x in U if mask>>x&1}
        if not uc(a) or not stable(a, roots):
            continue
        z = signed(a,w)
        assert z>=0
        count += 1
        if z:
            eta = min(eta, z)
            continue
        tight += 1
        no_empty += 0 not in a
        good = {x for x in U if stable(a,(x,)) and all(x|r in a for r in roots)}
        assert good == a
    return count,tight,no_empty,eta


def closure(a, r):
    a = set(a)
    while True:
        b = a | {x|y for x in a for y in a} | {x|t for x in a for t in r}
        if a == b:
            return a
        a = b


def interval(x,y):
    bits=y^x
    while True:
        yield x|bits
        if not bits: return
        bits=(bits-1)&(y^x)


def compress(f,m):
    current={x:x for x in f}
    for j in range(m):
        J=1<<j
        pool=set(current.values())
        current={x:(y|J if y|J not in pool else y) for x,y in current.items()}
    assert len(set(current.values()))==len(f)
    return current


def local_checks(m,s,roots,w):
    allY = range(1<<m)
    old = range(1<<s)
    C = len(old)
    r = tuple(t|(1<<(s+j)) for t in roots for j in range(m))
    rnd=Random(357+s+10*m)
    starts=[{0},{1},{1<<s},set(range(C))]
    starts += [set(rnd.sample(range(1<<(s+m)),k)) for k in range(1,min(6, 1<<(s+m))+1) for _ in range(9)]
    stats=[0,0,0]
    for seeds in starts:
        F=closure(seeds,r)
        B=[{x for x in old if x|(z<<s) in F} for z in allY]
        H={z for z in allY if z and signed(B[z],w)>0}
        qplus=sum(signed(B[z],w) for z in allY if z)
        q0=signed(B[0],w)
        assert q0 >= -Q(C,2)
        assert all(signed(B[z],w)>=0 for z in allY if z)
        eligible=sum(bool(B[z]) and not signed(B[z],w) for z in allY if z)
        if B[0] and not eligible:
            stats[0]+=1
            assert len(H)==(1<<m)-1
        if eligible:
            stats[1]+=1
        move=D=k=0
        for x in old:
            f={z for z in allY if x in B[z]}
            mp=compress(f,m)
            Qup=set(mp.values())
            covered=set()
            M=0
            for z,p in mp.items():
                each=set(interval(z,p))
                assert not covered&each
                assert each&f=={z}
                assert each-{z} <= H
                covered |= each
                M+=(p^z).bit_count()
            bdry=sum((z^(1<<j)) not in Qup for z in Qup for j in range(m))
            dx=sum(m-2*z.bit_count() for z in f)
            assert dx==2*M-bdry and dx<=M<=len(H)
            if f and 0 not in f:
                assert bdry>=m
                k+=1
            move+=M
            D+=dx
        if eligible: assert k>=-q0
        assert D<=move<=C*len(H) and D<=2*move-m*k
        if m>=2*C:  # singleton case eta=1
            assert qplus+q0>=Q(D,m)
            stats[2]+=1
    return stats


def affine_dual():
    p=3
    lines=[]
    for slope in range(p):
        lines.extend(frozenset((x,(slope*x+b)%p) for x in range(p)) for b in range(p))
    lines.extend(frozenset((b,y) for y in range(p)) for b in range(p))
    stars=[{i for i,a in enumerate(lines) if (x,y) in a} for x in range(p) for y in range(p)]
    assert len(lines)==12 and len(stars)==9
    assert all(len(a)==4 for a in stars)
    assert all(len(a&b)==1 for i,a in enumerate(stars) for b in stars[i+1:])
    assert all(sum(i in a for a in stars)==3 for i in range(12))
    beta=min(Q(t,(1<<t)-1) for t in range(1,4))
    assert beta==Q(3,7) and 3*beta==Q(9,7)
    theta=Q(7,9)
    assert theta*3*beta==1 and theta<1
    eta=Q(1,6)  # 12 old coordinates: raw score is a multiple of 1/6.
    bound=Q(2*(1<<12),eta)
    assert bound==49152 and 9*Q(5*4,15)==12
    return bound


if __name__=="__main__":
    print("Pair control:",fibre_tests((Q(1,2),)*2,(3,)))
    disj=fibre_tests((Q(1,2),Q(1,2),Q(0),Q(0)),(3,12))
    assert disj[2]>0, "need tight old tests with no empty row"
    print("Two disjoint pairs, only first weighted:",disj)
    print("Three triples on four points:",fibre_tests((Q(3,10),)+(Q(7,30),)*3,(7,11,13)))
    c=[local_checks(m,1,(1,),(Q(1),)) for m in range(1,5)]
    p=[local_checks(m,2,(3,),(Q(1,2),)*2) for m in range(1,5)]
    assert sum(x[0] for x in c+p) and sum(x[1] for x in c+p) and sum(x[2] for x in c)
    print("Generated compression controls, [no tight upper, tight upper, exact bound]:",c,p)
    print("AG(2,3) dual explicit four-uniform example bound:",affine_dual())
