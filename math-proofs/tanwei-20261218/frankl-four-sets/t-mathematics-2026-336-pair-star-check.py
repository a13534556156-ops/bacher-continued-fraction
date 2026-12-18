#!/usr/bin/env python3
"""Exact replay for TV #336, Faviel pair-star common leaves. Standard library."""
from itertools import combinations
from collections import Counter
from time import monotonic

OLD = 32
OLD_WEIGHTS = (3, 3, 2, 2, 2)
TRIPLES = (7, 11, 19)
SCORES = [sum(w*(1 if x>>i&1 else -1)
              for i,w in enumerate(OLD_WEIGHTS)) for x in range(OLD)]
COST = 8
M = 5
FULL_BITSET = (1 << OLD) - 1
Q0 = tuple(x for x in range(OLD) if x&3 == 3 and x&28)

def old_check():
    forced = [sum(1 << y for y in {x|g for g in TRIPLES})
              for x in range(OLD)]
    order = sorted(range(OLD), key=lambda x: (-x.bit_count(), x))
    groups = Counter()
    small_min = [10**9, 10**9]
    worst = [set(), set()]
    def leaf(F, rows, score):
        if not F:
            groups['empty'] += 1
        elif F & 1:
            groups['contains_empty'] += 1
            assert score >= 0
            assert set(Q0).issubset(rows)
            if score == 0:
                groups['zero_score_contains_empty'] += 1
        else:
            groups['nonempty_without_empty'] += 1
            assert score > 0
            P = tuple(x for x in range(OLD)
                      if forced[x] & (FULL_BITSET ^ F) == 0
                      and all((F >> (x|y)) & 1 for y in rows))
            assert set(rows).issubset(P)
            gaps = (M*score - COST*(len(P)-len(rows)),
                    M*score + COST*len(rows)
                    - sum(max(0, COST-SCORES[x]) for x in P))
            for i,gap in enumerate(gaps):
                assert gap >= 0
                if gap < small_min[i]:
                    small_min[i] = gap
                    worst[i] = {F}
                elif gap == small_min[i]:
                    worst[i].add(F)
    def rec(i,F,rows,score):
        if i == OLD:
            leaf(F,rows,score)
            return
        x = order[i]
        rec(i+1,F,rows,score)
        Q = F | (1<<x)
        if forced[x] & (FULL_BITSET ^ Q) == 0 and all((Q >> (x|y)) & 1 for y in rows):
            rows.append(x)
            rec(i+1,Q,rows,score+SCORES[x])
            rows.pop()
    rec(0,0,[],0)
    assert sum(groups[k] for k in ('empty','contains_empty','nonempty_without_empty')) == 530823
    assert groups['zero_score_contains_empty'] == 10
    # If the top is absent from a predecessor A contained in B, A intersect Q0 is
    # union-closed and its union omits a petal. Every Q0 row containing that
    # petal is missing, with scores 4,8,8,12, averaging COST.
    assert all(sorted(SCORES[x] for x in Q0 if x>>j&1) == [4,8,8,12]
               for j in range(2,5))
    assert set(x for x in range(OLD) if SCORES[x] > COST) == {31}
    print('POSITIVE', dict(groups), 'min margins', small_min,
          'min margins attained at', [len(z) for z in worst], flush=True)
    return groups, small_min

def negative_check():
    n=9
    gs = [3|(1<<i)|(1<<j) for i in range(2,5) for j in range(5,n)]
    Q0set=set(Q0)
    def core_box(j): return {x for x in range(OLD) if not (x>>j&1)} | Q0set
    sep=[]
    # L_j: leaf j absent -> full old cube; leaf j present -> Q0.
    for j in range(5,n):
        L = {x for x in range(1<<n) if not (x>>j & 1) or (x&31) in Q0set}
        sep.append((2,L))
    # T_i: B_i on nonempty leaf traces, A_i on the empty leaf trace.
    for i in range(2,5):
        A = {x for x in range(OLD) if not (x>>i & 1)}
        B = A | Q0set
        T = A | {x for x in range(32,1<<n) if (x&31) in B}
        sep.append((33,T))
    for j in range(2):
        B=core_box(j)
        sep.append((200,{x for x in range(1<<n) if (x&31) in B}))
    def bal(A): return tuple(sum(1 if x>>i&1 else -1 for x in A) for i in range(n))
    for mult, F in sep:
        assert all(x|g in F for x in F for g in gs)
        assert all(x|y in F for x,y in combinations(F,2))
    table=[(m,len(F),bal(F)) for m,F in sep]
    sums=tuple(sum(m*b[i] for m,_,b in table) for i in range(n))
    assert sums == (-12,-12,-4,-4,-4,-4,-4,-4,-4)
    assert sum(m for m,_,_ in table)==507
    # Actual UC extension on n + 9*507 labels. On tags T-minus-one use
    # that test, on full T use the cube, at no tags use generator closure.
    G={0}
    for e in gs: G |= {x|e for x in G}
    q=9
    literal_len=len(G)+(1<<n)+q*sum(m*l for m,l,_ in table)
    literal_bal=tuple(g+q*b for g,b in zip(bal(G),sums))
    assert max(literal_bal)<0 and len(G)==106
    print('NEGATIVE test table',table)
    print('NEGATIVE combined',sums, '; actual UC extension',
          dict(rows=literal_len, tags=q*507, old_balances=literal_bal))

if __name__ == '__main__':
    t=monotonic()
    negative_check()
    old_check()
    print('PASS TV #336',round(monotonic()-t,2),'seconds')

