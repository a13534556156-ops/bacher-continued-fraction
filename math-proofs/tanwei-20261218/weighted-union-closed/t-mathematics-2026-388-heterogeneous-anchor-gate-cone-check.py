#!/usr/bin/env python3
"""#388. Exact biased anchor test through 5 old coordinates; standard library only."""
from fractions import Fraction as F
from itertools import permutations
from math import prod
from random import Random
from collections import Counter

# A row mask encodes a subset; a family mask has bit (1<<row_mask).
# For each exceptional canonical family: (gate support T, outside cube
# vertex U, numerator, denominator) of a nonnegative Bernstein factor.
EXTRA = {
  0x88888999: [(19,0,1,1),(19,4,1,1),(19,8,11,8),(23,8,1,4),(27,4,1,1)],
  0x88888acf: [(31,0,3,11)],
  0x88898999: [(15,16,1,2)],
  0x88899999: [(15,16,1,4)],
  0x888a8acf: [(31,0,2,11)],
  0x888acccf: [(31,0,3,11)],
  0xaaaaaabf: [(25,0,1,1),(25,2,1,1),(25,4,11,8),(27,4,1,4),(29,2,1,1)],
  0xaaaaabbf: [(29,2,1,2)],
  0xaaaaabff: [(29,2,1,4)],
}
EXPECTED_CLASSES = {
  0x88888999:30, 0x88888acf:60, 0x88898999:10, 0x88899999:30, 0x888a8acf:60,
  0x888acccf:60, 0xaaaaaabf:30, 0xaaaaabbf:20, 0xaaaaabff:60,
}

def enum_and_verify(n):
    N=1<<n
    rank=[i.bit_count() for i in range(N)]
    bits=tuple(1<<i for i in range(N))
    after=[((1<<N)-1)^((1<<(i+1))-1) for i in range(N)]
    compat=[tuple((j, bits[i&j]) for j in range(i+1,N) if i&j!=i) for i in range(N)]
    # The score is L_C(a)=sum_i (1+a_i) g_i(C,a).  Row contributions at a=1_J:
    # zero if >=2 row elements outside J; +1 if exactly one;
    # 4|Y|-n-|J| otherwise.
    row_score=[]
    for Y in range(N):
        row_score.append(tuple(0 if rank[Y&~J]>=2 else
                     1 if rank[Y&~J]==1 else 4*rank[Y]-n-rank[J] for J in range(N)))
    T0=[0]+[T for T in range(N) if rank[T]>=3]
    def H(T,J):
        r=rank[T&J]
        return (1<<r)-rank[T]-r
    vectors=[tuple(0 if not T else H(T,J)*(1<<rank[J&~T]) for J in range(N)) for T in T0]
    masks=[]
    for J in range(N):
        v=[B[J] for B in vectors]
        mn,mx=min(v),max(v)
        masks.append((mn,mx,{z:sum(1<<i for i,y in enumerate(v) if z<=y)
                              for z in range(mn,mx+1)}))
    order=sorted(range(N),key=lambda J:(-rank[J],J))
    total=positive=0
    failed=[]
    def visit(C,avail,score):
        nonlocal total, positive
        total+=1
        if any(z>0 for z in score):
            positive+=1
            poss=(1<<len(T0))-1
            for J in order:
                lo,hi,t=masks[J]
                y=score[J]
                if y>lo:
                    poss = 0 if y>hi else poss&t[y]
                    if not poss:
                        failed.append((C,score))
                        break
        while avail:
            by=avail&-avail
            avail^=by
            y=by.bit_length()-1
            C1=C|by
            good=avail
            for z,bmeet in compat[y]:
                if not (C1&bmeet):
                    good&=~bits[z]
            visit(C1,good,tuple(x+z for x,z in zip(score,row_score[y])))
    visit(1,after[0],row_score[0])
    if n<5:
        assert failed==[]
    else:
        assert len(failed)==360
        # Verify each canonical raw certificate from scratch with fractions.
        for C,co in EXTRA.items():
            rows=[Y for Y in range(N) if C>>Y&1]
            assert 0 in rows and all(C>>(X&Y)&1 for X in rows for Y in rows)
            assert all(U&T==0 and num>=0 and den>0 for T,U,num,den in co)
            for J in range(N):
                L=sum(row_score[Y][J] for Y in rows)
                rhs=sum(F(p,q)*H(T,J) for T,U,p,q in co if J&~T==U)
                assert L<=rhs,(C,J,L,rhs)
        pmaps=[[sum(1<<p[i] for i in range(n) if X>>i&1) for X in range(N)]
               for p in permutations(range(n))]
        orbit={}
        for C in EXTRA:
            rows=[X for X in range(N) if C>>X&1]
            for m in pmaps:
                V=sum(1<<m[X] for X in rows)
                assert V not in orbit or orbit[V]==C
                orbit[V]=C
        assert set(orbit)=={C for C,_ in failed}
        assert dict(Counter(orbit.values()))==EXPECTED_CLASSES
    return (total, positive, len(failed))

def deficit(Fam,q,old=None):
    if old is None: old=len(q)
    w={X:prod(q[i] for i in range(len(q)) if X>>i&1) for X in Fam}
    return [sum(w[X] if X>>i&1 else -q[i]*w[X] for X in Fam) for i in range(old)]

def check_negative():
    q=[F(4,3)]*3+[F(20), F(100),F(100),F(100),F(1)]
    I=15
    Fm={I}
    for j in range(1<<4):
        if j==0: continue
        if j.bit_count()>=2: B=set(range(16))
        elif j<8:
            i=j.bit_length()-1
            B={X for X in range(16) if not (X>>i&1) or X&7==7}
        else:
            B={X for X in range(16) if not(X>>3&1) or X&9==9}
        Fm|={(j<<4)|X for X in B}
    assert len(Fm)==219 and I in Fm
    assert all(X|Y in Fm for X in Fm for Y in Fm)
    W=prod(1+x for x in q[:4])
    D=[d/W for d in deficit(Fm,q,old=4)]
    p=prod(x/(1+x) for x in q[:4])
    assert D==[p-F(400,343)+F(80,147),p-F(400,343),p-F(400,343),p-F(20,49)]
    assert all(d<0 for d in D)
    s=[1+1/x for x in q[:4]]
    assert prod(s)<sum(s) and prod(s[:3])>sum(s[:3])
    # Boundary belongs to the positive region: q=(1,1,3).
    sb=[F(2),F(2),F(4,3)]
    assert prod(sb)==sum(sb)
    assert all(prod(sb[i] for i in range(3) if X>>i&1)<=sum(sb[i] for i in range(3) if X>>i&1)
               for X in range(1,8))
    return D

def check_normalized_uniform():
    # Recovers heterogeneous sum normalized by q for arbitrary k-layer-stable tests;
    # test instances, not a replacement for the proof from multiaffinity and #383.
    r=Random(388)
    trials=0
    for n in range(2,8):
        for k in range(2,n+1):
            F0={X for X in range(1<<n) if X.bit_count()>=k}
            for j in range(12):
                B=set(F0)
                for s in range(6):
                    v=r.randrange(1<<n)
                    B|={v}|{v|X for X in B}
                q=[F(r.randrange(4*n,9*n),4) for _ in range(n)]
                assert sum(v/u for v,u in zip(deficit(B,q),q))>=0
                trials+=1
    return trials

got=[enum_and_verify(n) for n in range(1,6)]
assert [x[0] for x in got]==[2,8,90,4542,2747402]
assert got[-1]==(2747402,28455,360)
print("dimension / closed families / positive at a corner / masked-gate exceptions")
for n,t in enumerate(got,1):print(n,*t)
print("9 canonical templates with rational gate sums; all 360 labeled residuals covered")
print("219 actual union-closed rows; normalized old-coordinate deficits:", *check_negative())
print("normalized heterogeneous k-layer stress tests:", check_normalized_uniform())
