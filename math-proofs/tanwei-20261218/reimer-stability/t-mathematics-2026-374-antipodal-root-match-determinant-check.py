#!/usr/bin/env python3
"""Finite replay: downset face-complement determinants and occupied-pair transports."""
from itertools import product
from math import prod
from random import Random

def exact_det(mat):
    A=[row[:] for row in mat]
    n=len(A); prev=1; s=1
    for k in range(n-1):
        j=next((j for j in range(k,n) if A[j][k]),None)
        if j is None:return 0
        if j!=k:A[k],A[j]=A[j],A[k];s=-s
        p=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                val=A[i][j]*p-A[i][k]*A[k][j]
                assert val%prev==0
                A[i][j]=val//prev
            A[i][k]=0
        prev=p
    return s*A[-1][-1] if n else 1

def perfect(adj):
    mate={}
    def aug(y,seen):
        for x in adj[y]:
            if x in seen:continue
            seen.add(x)
            if x not in mate or aug(mate[x],seen):
                mate[x]=y;return True
        return False
    for y in sorted(adj,key=lambda y:(len(adj[y]),y)):
        assert aug(y,set())
    return mate

def subs(U):
    x=U
    while True:
        yield x
        if not x:break
        x=(x-1)&U

def upset(R,U):
    return {x for x in subs(U) if any(x&r==r for r in R)}

def all_upsets(d):
    F=(1<<d)-1
    for m in range(1,1<<(1<<d)):
        Q={x for x in subs(F) if m>>x&1}
        if all(x|(1<<i) in Q for x in Q for i in range(d)):
            yield Q

def roots(Q):
    return {x for x in Q if not any((x^(1<<i)) in Q for i in range(x.bit_length()) if x>>i&1)}

def square_checks(Q,U,rng):
    D=sorted(U^y for y in Q)
    s=(-1)**sum(x.bit_count() for x in D)
    H=[[int(not w&x) for x in D] for w in D]
    assert exact_det(H)==s
    # Prescribe ANY face containing each row's base, not just a facet.
    choices=[[y for y in D if y&w==w] for w in D]
    total=prod(map(len,choices))
    samples=product(*choices) if total<=64 else ([rng.choice(z) for z in choices] for _ in range(16))
    count=0
    for F in samples:
        L=[[int((x&f)==(f^w)) for x in D] for w,f in zip(D,F)]
        assert exact_det(L)==s
        m=perfect({w:[x for x,a in zip(D,L[i]) if a] for i,w in enumerate(D)})
        assert set(m)==set(D) and set(m.values())==set(D)
        count+=1
    # Different positive root weights for every individual target.
    rowweights=[[rng.randrange(0,8) for f in faces] for faces in choices]
    L=[[sum(t for f,t in zip(faces,ws) if (x&f)==(f^w)) for x in D]
       for w,faces,ws in zip(D,choices,rowweights)]
    assert exact_det(L)==s*prod(sum(ws) for ws in rowweights)
    return count

def transport(R,U):
    Q=upset(R,U);seen=set();cache={}
    for y in subs(U):
        for z in sorted(Q):
            common=y&z
            diff=y^z
            key=(common,diff)
            if key not in cache:
                present=common|diff
                pr={r&diff for r in R if r&present==r}
                V=upset(pr,diff)
                assert V
                label={t:min(r for r in pr if r&t==r) for t in V}
                S={diff^v for v in V}
                mat=perfect({t:[s for s in S if s|label[t]==t] for t in V})
                cache[key]=mat
            New=common|cache[key][y&diff]
            Other=common|(diff^(New&diff))
            assert y&New==y and Other&z==Other
            assert New&Other==common and New|Other==y|z
            assert any(y|r==New for r in R)
            assert (New,Other) not in seen
            seen.add((New,Other))
    assert seen=={(x,w) for x in Q for w in subs(U)}
    return len(seen)

rng=Random(374)
for d in (1,2,3,4):
    U=(1<<d)-1
    sq=prescr=routes=0
    for Q in all_upsets(d):
        sq+=1
        prescr+=square_checks(Q,U,rng)
        routes+=transport(roots(Q),U)
    print(d,'up-sets',sq,'prescriptions',prescr,'transport pairs',routes)
# All families of roots on 3 coordinates, including redundant roots.
routes=0
for m in range(1,256):
    R={x for x in range(8) if m>>x&1}
    routes+=transport(R,7)
print('arbitrary root families 255, pairs',routes)
# Neither restriction can be silently imposed on the stronger witness property.
assert {0|r for r in (1,2)}=={1,2} # false->true would also need 3
assert {x|r for x in (1,2,4) for r in (3,5,6) if not x&r}=={7}
print('PASS')
