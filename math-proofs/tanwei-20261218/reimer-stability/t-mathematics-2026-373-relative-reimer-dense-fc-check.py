#!/usr/bin/env python3
"""Standard-library finite controls for Tanwei #373."""
from collections import deque
from itertools import combinations

def nonempty_uc(n):
    M=1<<n
    for mask in range(1,1<<M):
        B={x for x in range(M) if mask>>x&1}
        if all((x|y) in B for x,y in combinations(B,2)):
            yield B

def rise(B,d):
    f={x:x for x in B}
    for i in range(d):
        c=set(f.values()); v=1<<i
        f={x:((y|v) if (y|v) not in c else y) for x,y in f.items()}
    return f

def subs(x):
    y=x
    while True:
        yield y
        if not y:break
        y=(y-1)&x

def flow_check(B,U,Q,weight):
    # Uniform source/upper-conditioned target for the chosen product weights.
    M=len(weight); ys=sorted(Q); qi={y:j for j,y in enumerate(ys)}
    L=sum(weight); H=sum(weight[y] for y in Q)
    s=M+len(Q); t=s+1
    edges=[[] for _ in range(t+1)]
    def link(x,y,c):
        edges[x].append([y,c,len(edges[y])]);edges[y].append([x,0,len(edges[x])-1])
    for x in range(M):
        link(s,x,weight[x]*H)
        for y in {x|b for b in B}:
            assert y in qi
            if x in U:assert y in B
            link(x,M+qi[y],L*H)
    for y in ys:link(M+qi[y],t,weight[y]*L)
    f=0
    while True:
        pred=[None]*(t+1); pred[s]=(-1,-1); queue=deque([s])
        while queue and pred[t] is None:
            x=queue.popleft()
            for k,(y,c,_) in enumerate(edges[x]):
                if c and pred[y] is None:
                    pred[y]=(x,k);queue.append(y)
        if pred[t] is None:break
        z=t;w=L*H
        while z!=s:
            x,k=pred[z];w=min(w,edges[x][k][1]);z=x
        z=t
        while z!=s:
            x,k=pred[z];y,c,j=edges[x][k]
            assert y==z
            edges[x][k][1]-=w;edges[z][j][1]+=w;z=x
        f+=w
    assert f==L*H
    assert L*sum(weight[b] for b in B)>=H*sum(weight[u] for u in U)

def verify(B,d):
    M=1<<d; N=len(B)
    U={y for y in range(M) if all(x|y in B for x in B)}
    Q={y for y in range(M) if any((x&y)==x for x in B)}
    S=sum(x.bit_count() for x in B)
    T=len(U)
    assert N*M>=T*len(Q)
    R=rise(B,d); C=set(R.values())
    slots=set(); moves=0
    for x,y in R.items():
        assert (x&y)==x
        for z in subs(x^y):
            a=x|z
            assert a in Q and a not in slots
            slots.add(a)
        moves+=(x^y).bit_count()
    assert moves<=len(Q)-N
    assert (1<<moves)*N**N<=len(Q)**N
    assert (1<<(2*S))*len(Q)**(2*N)>=(M*M*N)**N
    assert (1<<(2*S))*N**N>=T**(2*N)
    assert (1<<(2*S))>=T**N
    # The exact L1 deficient-frequency inequality, cleared of denominators.
    v=sum(max(0,N-2*sum(bool(x&(1<<i)) for x in B)) for i in range(d))
    assert v*T<=N*(M-T)
    if 3*T>=2*M:assert 2*S>=d*N
    flow_check(B,U,Q,[1]*M)
    if d<=3:
        weight=[]
        for x in range(M):
            q=1
            for i in range(d):q*=i+2 if x>>i&1 else i+3
            weight.append(q)
        flow_check(B,U,Q,weight)

for d in range(1,5):
    n=0
    for B in nonempty_uc(d):
        verify(B,d);n+=1
    print(d,"exhaustive UC",n,flush=True)

def bound(d,r):return d*r-2*sum(j.bit_count() for j in range(r))
for d in range(1,11):
    M=1<<d
    pop=0
    for r in range(M+1):
        b=d*r-2*pop
        if 3*r<=M:assert b>=2*r
        if 3*r<=2*M:assert b>=r
        pop+=r.bit_count()
for j in range(1,6):
    d=2*j+1; face=1<<(d-1); r=(face-1)//3
    G=set(range(face-r,face))
    U=set(range(face))|{face|x for x in G}
    assert 3*len(U)==2*(1<<d)-1
    assert bound(d-1,r)==2*r
    assert all(x|y in U for x,y in combinations(U,2))
    assert 2*sum(x.bit_count() for x in U)-d*len(U)==-1
    # Every feasible high-density dyadic hole count attains the joint deficit
    # bound if all missing rows lie in an upper coordinate slice.
    for k in (0,1,face//3,face//2,face):
        s=face-k
        U2=set(range(face))|{face|x for x in range(face-s,face)}
        N=len(U2); deficit=sum(max(0,N-2*sum(bool(x&(1<<i)) for x in U2)) for i in range(d))
        assert deficit==k
print("profiles, exact scalar sharpness, and uniform-weight near 2/3 obstruction: PASS")
