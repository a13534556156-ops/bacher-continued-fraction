#!/usr/bin/env python3
"""TV #351 checks: finite local audit and exact constants (not a search for FC)."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from random import Random

H = 770761
C0 = 10**6
T_REV = 1270
T_X = 511000
K_ANNOUNCED = 10**21

def cap_constants():
    # Coefficients of D+1 or sqrt(D+1), as stated in the manuscript.
    r = C0*C0 + 2*C0 + 10
    u = C0 + 11
    pairs = 6*r + 16*(C0+3)
    light = 16*(H-1)*pairs
    heavy = 60*r + 36 + 3*u*513000
    assert light + heavy < K_ANNOUNCED
    assert C0-3 > max(H,35606,T_REV,T_X)
    print('explicit replay bound light / heavy / total (< 10^21)',light,heavy,light+heavy)

def role_case():
    A = set(range(4))
    RA = {frozenset((0,1,2)),frozenset((0,1,3))}
    def fgood(G):
        for v in range(6):
            E=[e-{v} for e in G if v in e]
            if len(E)>3:return False
            if len(E)==3:
                if not set.intersection(*map(set,E)) and any(x&y for x,y in combinations(E,2)):
                    return False
        return True
    good=Counter()
    for T in combinations(range(6),3):
        T=frozenset(T)
        X=T&A
        if not X or T in RA:continue
        if len(X)==3:
            assert not fgood(RA|{T})
        elif X=={0,1}:good['core-pair']+=1;assert fgood(RA|{T})
        elif X=={2,3}:good['T1']+=1;assert fgood(RA|{T})
        elif len(X)==2 or X in ({0},{1}):assert not fgood(RA|{T})
        else:
            assert X in ({2},{3});assert fgood(RA|{T});good['petal']+=1
    assert good=={'core-pair':2,'T1':2,'petal':2}
    # The 123,124,345 strict weighted certificate within #341.
    w=[14,14,15,15,8]; blocks=[(0,1),(2,),(3,),(4,)]
    edges=[(0,1),(0,2),(1,2,3)]
    ratios=[]
    for i,B in enumerate(blocks):
        acc=Fraction(0)
        for e in edges:
            if i not in e:continue
            F=[v for j in e if j!=i for v in blocks[j]]
            b=min(Fraction(sum(w[v] for v in Q), (1<<k)-1)
                  for k in range(1,len(F)+1) for Q in combinations(F,k))
            acc+=b/len(B)
        ratios.append(acc/w[B[0]])
    assert min(ratios)==Fraction(15,14)
    print('heavy-triple shapes surviving the flower test before T1 exclusion',good)

def model(n, flip=None):
    blocks=[tuple(range(i,min(i+4,n))) for i in range(0,n,4)]
    roots=[]; M={}
    for i,B in enumerate(blocks):
        if len(B)<4:roots.append(());continue
        a,b,c,d=B
        rr=((a,b,c),(a,b,d)) if i!=flip else ((a,b,c),(a,c,d))
        roots.append(rr)
        for R in rr:
            for x in range(B[-1]+1,n):
                M[tuple(sorted((*R,x)))]=i
    return blocks,roots,M

def selected_pairs(n, missing, C):
    blocks,roots,M=model(n)
    d=[0]*len(blocks)
    for e in missing:d[M[e]]+=1
    L=[n-1-B[-1] for B in blocks]
    good=[len(B)==4 and t>=C+2*q for B,t,q in zip(blocks,L,d)]
    P=set()
    for i,B in enumerate(blocks):
        if not good[i]:
            P.update(combinations(B,2))
            P.update((x,y) for x in B for y in range(B[-1]+1,n))
    for e in missing:
        i,j=M[e],e[-1]//4
        assert i<j
        P.update(product(blocks[i],blocks[j]))
    for i,B in enumerate(blocks):
        if good[i] and d[i]:
            for j in range(i+1,len(blocks)):
                if good[j] and L[j]<C+2*d[i]:
                    P.update(product(B,blocks[j]))
    return P,good,blocks,roots,M

def coverage_controls():
    rng=Random(351)
    seen=Counter()
    for n in range(12,26):
        _,_,M0=model(n)
        for num in (0,1,3,8):
            missing=set(rng.sample(sorted(M0),num))
            C=8 # symbolic bookkeeping control, NOT the FC threshold
            pp,safe,B,R,M=selected_pairs(n,missing,C)
            cast=[frozenset(e) for e in B if len(e)==4]
            for e in combinations(range(n),4):
                if e in M or frozenset(e) in cast or any(p in pp for p in combinations(e,2)):
                    continue
                i=e[0]//4
                assert safe[i]
                ee=set(e)
                W=ee.intersection(B[i])
                Y=ee-set(B[i])
                assert Y
                core=set(B[i][:2])
                special=W==core or (len(W)==1 and not W&core)
                if not special:
                    anc=[i]; after=i
                    legs=[tuple(sorted((*r,x))) for r in R[i] for x in Y]
                else:
                    j=min(Y)//4
                    assert safe[j]
                    anc=[i,j]; after=j
                    legs=[tuple(sorted((*r,x))) for r in R[i] for x in (set(B[j])|Y)]
                    legs.extend(tuple(sorted((*r,x))) for r in R[j] for x in Y if x>B[j][-1])
                assert all(x in M and x not in missing for x in legs)
                V=set().union(ee,*(set(B[j]) for j in anc))
                Y0=[y for y in range(B[after][-1]+1,n) if y not in V
                    and all(tuple(sorted((*r,y))) not in missing for j in anc for r in R[j])]
                assert len(Y0)>=C-3
                seen['two-block' if special else 'one-block']+=1
    assert min(seen.values())>100
    print('uncaptured combinatorial controls with valid local premises',seen)

def order_charges():
    checked=0
    for m in range(1,7):
        for e in product(range(3),repeat=m):
            for b in product((0,1),repeat=m):
                D=sum(e)
                r=isqrt(D)+1
                for T in (1,2,3):
                    if all(sum(b[i+1:])<T+e[i] for i in range(m) if b[i]):
                        assert sum(b)<=T+4+r+4*D//r
                        checked+=1
    print('toy donor-end tests with valid reverse constraints',checked)

def necessary_order_control():
    for m in (2,3,5,8,12):
        n=4*m*m
        ix=m*m-m-1
        B,_,M=model(n)
        _,_,M2=model(n,ix)
        internal={b for b in B if len(b)==4}
        D=len(set(M)-set(M2))
        extra=len((set(M2)|internal)-(set(M)|internal))
        assert D==extra==4*m
        assert len(M2)==len(M)
    print('altered one block role: D=extra=4m, D=o(n), no size gain')

if __name__=='__main__':
    cap_constants()
    role_case()
    coverage_controls()
    order_charges()
    necessary_order_control()
