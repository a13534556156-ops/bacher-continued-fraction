#!/usr/bin/env python3
"""TV #338: six-point NC gadget; exact small Morris-class overlap."""
from itertools import combinations
from fractions import Fraction
def ms(*s):
    return sum(1<<i for i in s)
P3=(ms(0,1,2),ms(0,1,3),ms(2,4,5))
P4=(ms(0,1,2,3),ms(2,3,4,5))
def nc_gadget():
    choices=[
        (ms(0,1),(ms(2),ms(3)),57),
        (ms(2),(ms(0,1),ms(4,5)),25),
        (ms(3),(ms(0,1),ms(2,4,5)),11),
        (ms(4,5),(ms(2),),23),
    ]
    G=P3+P4
    def bal(F):
        return tuple(sum(1 if x>>i&1 else -1 for x in F) for i in range(6))
    rows=[]
    for W,petals,copies in choices:
        X={x for x in range(64) if x&W==0 or (x&W==W and any(x&p==p for p in petals))}
        assert all(x|y in X for x,y in combinations(X,2))
        assert all(x|g in X for x in X for g in G)
        rows.append((len(X),copies,bal(X)))
    v=tuple(sum(q*b[i] for k,q,b in rows) for i in range(6))
    assert v==(-1,-1,-5,-3,-1,-1)
    U={0}
    for g in G: U|={x|g for x in U}
    b=bal(U)
    r=1
    while max(b[i]+r*v[i] for i in range(6))>=0:r+=1
    print('six-point tests',rows,'combined',v,'tag copies',r*sum(x[1] for x in rows),
          'literal rows',len(U)+64+r*sum(k*q for k,q,_ in rows),
          'literal old balance',tuple(b[i]+r*v[i] for i in range(6)))
def make_G(t,s):
    G=set()
    n=6*t+4*s
    for k in range(t+s):
        a=6*k if k<t else 6*t+4*(k-t)
        P=P3 if k<t else P3[:2]
        Q=P4 if k<t else P4[:1]
        end=a+(6 if k<t else 4)
        G|={x<<a for x in Q}
        G|={x<<a|(1<<y) for x in P for y in range(end,n)}
    assert len(G)==(n*n-28*t-12*s)//4
    return G,n
def compare(t,s,order):
    G,n=make_G(t,s)
    H=set()
    used=set()
    for block in order:
        assert len(block)==4 and not used.intersection(block)
        used.update(block); x,y,z,u=block
        H.add(ms(*block))
        for a in set(range(n))-used:
            H.add(ms(x,y,z,a));H.add(ms(x,y,u,a))
    assert len(used)==n
    assert len(H)==n*(n-3)//4
    expected=sum(n-6*i for i in range(1,t+1))
    assert len(G-H)<=expected+t
    return len(G),len(H),len(G&H),len(G^H)
def preserved(t,s):
    assert t%2==0
    A=[tuple(range(6*i,6*i+4)) for i in range(t)]
    A += [tuple(range(6*t+4*i,6*t+4*i+4)) for i in range(s)]
    A += [(6*i+4,6*i+5,6*i+10,6*i+11) for i in range(0,t,2)]
    return compare(t,s,A)
def d4_and_width():
    G=(ms(0,1,2),ms(0,1,3),ms(3,4,5),ms(5,6,7))
    P=G+(ms(0,1,2,3),)
    info=[
        (ms(0,1),(ms(2),ms(3)),80),
        (ms(2),(ms(0,1),),81),
        (ms(3),(ms(0,1),ms(4,5)),156),
        (ms(4),(ms(3,5),),96),
        (ms(5),(ms(3,4),ms(6,7)),129),
        (ms(6),(ms(5,7),),66),
        (ms(7),(ms(5,6),),66),
    ]
    b=[Fraction(0) for i in range(8)]
    for W,petals,c in info:
        F={x for x in range(256) if not(x&W) or (x&W==W and any(x&p==p for p in petals))}
        assert all(x|y in F for x,y in combinations(F,2))
        assert all(x|g in F for x in F for g in P)
        L=(1<<(9-W.bit_count()))-len(F)
        assert L>0
        for i in range(8):b[i]+=c*Fraction(sum(1 if x>>i&1 else -1 for x in F),L)
    assert b==[-1]*8
    # Two width lower-bound ingredients on the patch.
    assert (G[0]|G[1]|G[2]|G[3]).bit_count()==8
    assert all((u&v)>0 for u,v in zip(G,G[1:]))
    assert max(sum(x&p==p for x in G) for p in map(lambda a:ms(*a),combinations(range(8),2)))==2
    print('eight-point width gadget',b)

def exhaustive_n12():
    G,n=make_G(2,0)
    pts=set(range(n))
    roots={ms(*T):{y for y in range(n) if y not in T and ms(*T,y) in G}
           for T in combinations(range(n),3)}
    def add(B,L):
        ans=0
        for pair in combinations(B,2):
            z,u=sorted(set(B)-set(pair))
            ans=max(ans,len(roots[ms(*pair,z)]&L)+len(roots[ms(*pair,u)]&L))
        return ans+(ms(*B) in G)
    best=0
    checked=0
    for B in combinations(range(n),4):
        P=pts-set(B)
        v=add(B,P)
        for C in combinations(sorted(P),4):
            D=P-set(C)
            k=v+add(C,D)+(ms(*D) in G)
            best=max(best,k)
            checked+=1
    assert checked==34650
    sym=len(G)+n*(n-3)//4-2*best
    print('n=12 exact', 'ordered partitions', checked, 'maximum overlap',best,'minimum symdiff',sym)
    assert best==15 and sym==19
    return best
if __name__=='__main__':
    nc_gadget()
    d4_and_width()
    for t,s in [(2,0),(4,0),(6,3),(20,10),(24,25)]:
        print('explicit candidate',t,s,preserved(t,s))
    exhaustive_n12()
