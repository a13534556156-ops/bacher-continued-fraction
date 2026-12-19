#!/usr/bin/env python3
"""#476: exact support, rational affinity cycles and finite-word controls."""
from collections import defaultdict, deque
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import prod

getcontext().prec = 70


def dec(x):
    return D(x.numerator)/D(x.denominator)


def l(x):
    return dec(x).ln()


def transpose(P):
    return tuple(zip(*P))


def validate(P,pi):
    n=len(P)
    assert all(sum(row)==1 and all(x>=0 for x in row) for row in P)
    assert sum(pi)==1 and all(x>0 for x in pi)
    assert all(sum(pi[i]*P[i][j] for i in range(n))==pi[j] for j in range(n))
    assert all(bool(P[i][j])==bool(P[j][i]) for i in range(n) for j in range(n))


def reverse(P,pi):
    return tuple(tuple(pi[j]*P[j][i]/pi[i] for j in range(len(P))) for i in range(len(P)))


def paired(P,labels):
    n=len(P)
    adj={}
    for i,j in product(range(n),repeat=2):
        if labels[i]==labels[j]:
            adj[i,j]=[(k,s) for k in range(n) if P[i][k]
                            for s in range(n) if P[j][s] and labels[k]==labels[s]]
    return adj


def components(adj):
    seen=set()
    for root in adj:
        if root in seen:
            continue
        todo=[root]
        cur={root}
        while todo:
            u=todo.pop()
            for v in adj[u]:
                if v not in cur:
                    cur.add(v)
                    todo.append(v)
        seen.update(cur)
        yield cur


def affinity_test(P,Q,adj,C):
    root=next((u for u in sorted(C) if u[0]==u[1]),min(C))
    pot={root:F(1)}
    trace={root:[root]}
    todo=deque([root])
    while todo:
        u=todo.popleft()
        i,j=u
        for v in adj[u]:
            k,s=v
            a=P[i][k]*Q[j][s]/(Q[i][k]*P[j][s])
            if v not in pot:
                pot[v]=a*pot[u]
                trace[v]=trace[u]+[v]
                todo.append(v)
            elif pot[v]!=a*pot[u]:
                loop=trace[u]+trace[v][::-1]
                A,B=map(tuple,zip(*loop))
                return False,(A,B)
    return True,pot


def product_path(P,A):
    return prod(P[i][j] for i,j in zip(A,A[1:]))


def proof_gap(P,Q,pi,labels,A,B):
    assert A!=B and A[0]==B[0] and A[-1]==B[-1]
    assert tuple(labels[i] for i in A)==tuple(labels[i] for i in B)
    a,b=product_path(P,A),product_path(P,B)
    c,d=product_path(Q,A),product_path(Q,B)
    assert all(x>0 for x in (a,b,c,d))
    assert a*d!=b*c
    p,q=F(a,a+b),F(c,c+d)
    weight=pi[A[0]]*(a+b)/(len(A)-1)
    return p,q,weight,2*weight*(p-q)**2


def bridge_ratios(P,Q,lab,m):
    buckets=defaultdict(set)
    todo=[((i,), F(1), F(1)) for i in range(len(P))]
    for _ in range(m):
        todo=[(A+(j,), p*P[A[-1]][j],q*Q[A[-1]][j])
              for A,p,q in todo for j in range(len(P)) if P[A[-1]][j]]
    for A,p,q in todo:
        buckets[A[0],A[-1],tuple(lab[i] for i in A)].add(p/q)
    return buckets


def macro_words(P,pi,lab,m):
    todo={(i,(lab[i],)):pi[i] for i in range(len(P))}
    for _ in range(m):
        out=defaultdict(F)
        for (i,w),p in todo.items():
            for j,q in enumerate(P[i]):
                if q:
                    out[j,w+(lab[j],)] += p*q
        todo=out
    out=defaultdict(F)
    for (i,w),p in todo.items():
        out[w] += p
    assert sum(out.values())==1
    return out


def irreversibility(P,Q,pi):
    return sum(dec(pi[i]*p)*l(p/Q[i][j]) for i,row in enumerate(P)
               for j,p in enumerate(row) if p)


def complete_cycle(which):
    P=[[F(1,16) if i!=j else F(0) for j in range(4)] for i in range(4)]
    if which=='preserve':
        for i,s in ((0,F(1,32)),(1,F(1,16))):
            P[i][2]=2*s
            P[2][i]=s
            P[3][i]=2*s
            P[i][3]=s
        P[2][3]=F(3,16)
        P[3][2]=F(3,32)
    else:
        for i in range(3):
            P[i][(i+1)%3]=F(1,8)
    for i in range(4):
        P[i][i]=1-sum(P[i])
    return P,[F(1,4)]*4,(0,0,1,2)


def walk_cycle():
    P=[[F(0)]*6 for _ in range(6)]
    for i in range(6):
        P[i][i]=P[i][(i-1)%6]=F(1,4)
        P[i][(i+1)%6]=F(1,2)
    return P,[F(1,6)]*6


def cover(p0,q0,p1,q1):
    P=[[F(0)]*8 for _ in range(8)]
    for s,p,q in ((0,p0,q0),(4,p1,q1)):
        for i in range(3):
            P[s+i][s+(i+1)%3]=p
            P[s+i][s+(i-1)%3]=q
    for i,j in ((0,7),(4,3),(1,3),(5,7)):
        P[i][j]=P[j][i]=F(1,8)
    for i in range(8):
        P[i][i]=1-sum(P[i])
    return P,[F(1,8)]*8,tuple(i%4 for i in range(8))


def unifilar_rates(P,Q,pi,labels):
    for row in P:
        labs=[labels[i] for i,p in enumerate(row) if p]
        assert len(labs)==len(set(labs))
    adj=paired(P,labels)
    out,dead=[],[]
    for C in components(adj):
        if any(len(adj[i,j])!=sum(bool(p) for p in P[i]) for i,j in C):
            dead.append(C)
            continue
        n=len(P)
        count=[sum(i==k for i,j in C) for k in range(n)]
        assert len(set(count))==1 and count[0]>0
        k=count[0]
        mass={(i,j):pi[i]/k for i,j in C}
        incoming=defaultdict(F)
        rate=D(0)
        for i,j in C:
            for u,v in adj[i,j]:
                incoming[u,v] += mass[i,j]*P[i][u]
                rate += dec(mass[i,j]*P[i][u])*l(P[i][u]/Q[j][v])
        assert incoming==mass
        out.append((C,rate))
    return out,dead


def main():
    err=D('1e-62')
    records=0
    P,pi,lab=complete_cycle('preserve')
    validate(P,pi)
    Q=reverse(P,pi)
    G=paired(P,lab)
    assert all(affinity_test(P,Q,G,C)[0] for C in components(G))
    assert abs(irreversibility(P,Q,pi)-D(9)/128*l(F(2)))<err
    assert (P[0][2]+P[1][2])/2==F(3,32)
    assert (P[3][0]*P[0][2]+P[3][1]*P[1][2])/sum(P[3][:2])==F(5,48)
    for m in range(1,7):
        U,V=macro_words(P,pi,lab,m),macro_words(Q,pi,lab,m)
        assert U.keys()==V.keys()
        for w,p in U.items():
            k=sum(int((a+1)%3==b)-int((b+1)%3==a) for a,b in zip(w,w[1:]))
            assert p/V[w]==F(2)**k
            records+=1

    P,pi,lab=complete_cycle('lose')
    validate(P,pi)
    Q=reverse(P,pi)
    G=paired(P,lab)
    [(ok,found)]=[affinity_test(P,Q,G,C) for C in components(G)]
    assert not ok and len(found[0])-1<=2*len(G)-1
    proof_gap(P,Q,pi,lab,*found)
    p,q,w,b=proof_gap(P,Q,pi,lab,(0,0,2),(0,1,2))
    assert (p,q,w,b)==(F(3,4),F(24,25),F(1,128),F(441,640000))

    P,pi=walk_cycle()
    lab=(0,1,2,3,2,1)
    validate(P,pi)
    Q=reverse(P,pi)
    G=paired(P,lab)
    CC=list(components(G))
    assert all(any(i==j for i,j in C) for C in CC)
    assert all(len(s)==1 for s in bridge_ratios(P,Q,lab,2).values())
    assert any(len(s)>1 for s in bridge_ratios(P,Q,lab,3).values())
    p,q,w,b=proof_gap(P,Q,pi,lab,(0,1,2,3),(0,5,4,3))
    assert (p,q,w,b)==(F(8,9),F(1,9),F(1,128),F(49,5184))
    for m in range(1,8):
        U,V=macro_words(P,pi,lab,m),macro_words(Q,pi,lab,m)
        assert U==V
        records+=len(U)

    P,pi=walk_cycle()
    lab=(0,1,2,0,3,4)
    Q=reverse(P,pi)
    rates,dead=unifilar_rates(P,Q,pi,lab)
    assert len(rates)==1 and dead and rates[0][0]=={(i,i) for i in range(6)}
    assert abs(rates[0][1]-irreversibility(P,Q,pi))<err

    for counter in (False,True):
        p0,q0=F(1,4),F(1,8)
        p1,q1=(F(1,8),F(1,4)) if not counter else (F(1,8),F(3,32))
        P,pi,lab=cover(p0,q0,p1,q1)
        validate(P,pi)
        Q=reverse(P,pi)
        G=paired(P,lab)
        CC=list(components(G))
        rates,dead=unifilar_rates(P,Q,pi,lab)
        assert len(CC)==len(rates)==2 and not dead
        diag=next(r for C,r in rates if (0,0) in C)
        off=next(r for C,r in rates if (0,4) in C)
        assert abs(diag-irreversibility(P,Q,pi))<err
        assert not next(affinity_test(P,Q,G,C)[0] for C in CC if (0,4) in C)
        for m in (2,3,4,5):
            assert all(len(s)==1 for s in bridge_ratios(P,Q,lab,m).values())
        if not counter:
            assert off==0 and abs(diag-D(3)/32*l(F(2)))<err
            for m in range(1,8):
                U,V=macro_words(P,pi,lab,m),macro_words(Q,pi,lab,m)
                assert U==V
                records+=len(U)
        else:
            assert off>diag
            print('same support, nonconservative paired cycle but exact rate:',format(diag,'.12g'),
                  '; rejected off-diagonal rate:',format(off,'.12g'))

    print('exact finite-word time-reversal comparisons:',records)
    print('strict 2-step selected bridge Pinsker bound: 441/640000')
    print('C6: every 2-bridge passes but 3-edge bridge gives 7 log(2)/384')
    print('unifilar support: other lift either dies, loses everything, or loses nothing')
    print('author replay: PASS')


if __name__=='__main__':
    main()
