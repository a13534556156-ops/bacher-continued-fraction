"""TV #335 exact projection-pruning lifts, clone peeling and extremal controls."""
from itertools import combinations,product
from math import comb
from functools import lru_cache

def support(F):
    a=0
    for x in F:a|=x
    return a

def subs(mask):
    x=mask
    while True:
        yield x
        if x==0:break
        x=(x-1)&mask

def uclosure(F):
    C={0}
    for x in F:C|={x|y for y in C}
    return C

def balances(F, S):
    return tuple(2*sum((x>>i)&1 for x in F)-len(F)
                 for i in range(S.bit_length()) if (S>>i)&1)

def tagmerge(G,bags,S):
    A=uclosure(G)
    assert len(bags)>=2 and all(A<=B for B in bags)
    U=support(x for K in [A]+bags for x in K)
    offset=U.bit_length()
    T=((1<<len(bags))-1)<<offset
    ext=uclosure({x&~S for B in [A]+bags for x in B})
    F=set(A)
    for j,B in enumerate(bags):F|={x|(T^(1<<(offset+j))) for x in B}
    F|={T|x|y for x,y in product(subs(S),ext)}
    assert G<=F
    assert len(F)==len(A)+sum(map(len,bags))+(1<<S.bit_count())*len(ext)
    expected=tuple(sum(o) for o in zip(balances(A,S),*(balances(B,S) for B in bags)))
    assert balances(F,S)==expected
    return F

def centre_tests(blocks,E):
    C=support(blocks);ans=[]
    for i,b in enumerate(blocks):
        neigh=[blocks[j if k==i else k] for k,j in E if i in (k,j)]
        F={x for x in subs(C) if not (x&b) or (x&b)==b and any((x&v)==v for v in neigh)}
        assert all(x|y in F for x,y in product(F,repeat=2))
        ans.append(F)
    return ans

def nonclone_explicit():
    # projection on C is the non-FC mixed star [2,1,1]
    C=15;O=48;S=C|O;blocks=[3,4,8];E=[(0,1),(0,2)]
    P={blocks[i]|blocks[j] for i,j in E}
    f=centre_tests(blocks,E)
    FC=tagmerge(P,[f[0]]*16+[f[1]]*3+[f[2]]*3,C)
    assert len(FC)==192 and balances(FC,C)==(-2,)*4
    assert all(x|y in FC for x,y in product(FC,repeat=2))
    # Full generator has 4 uniform spikes, no three same-incidence points.
    G={a|(1<<j) for a,j in product(P,(4,5))}
    assert len(G)==4 and all(x.bit_count()==4 for x in G)
    assert not eligible(frozenset(G))
    assert {a&C for a in G}==P and all(a&C for a in G)
    FO={0};LC=uclosure(P)
    KO=set(FO)|{a|b for a,b in product(LC-{0},subs(O))}
    lifted_FC={(a&C)|((a&~C)<<2) for a in FC}
    KC={a|b for a,b in product(lifted_FC,subs(O))}
    assert balances(KO,S)==(11,11,3,3,-1,-1)
    assert balances(KC,S)==(-8,-8,-8,-8,0,0)
    assert G<=KO and G<=KC
    F=tagmerge(G,[KO]*3+[KC]*6,S)
    assert all(x|y in F for x,y in product(F,repeat=2))
    assert all(x<0 for x in balances(F,S))
    print("non-clone spikes: original edge masks",sorted(G),"full extension rows",len(F),
          "old balances",balances(F,S),"projection witness rows",len(FC))

def eligible(G):
    d=support(G).bit_length();Q={}
    for j in range(d):
        C=frozenset(x for x in G if (x>>j)&1)
        if C:Q[C]=Q.get(C,0)+1
    return tuple(C for C,c in Q.items() if c>=3)

def rounds(G):
    out=[];G=frozenset(G)
    while True:
        C=eligible(G)
        if not C:return G,out
        union=frozenset.union(*C)
        G=G-union;out.append(union)

@lru_cache(None)
def endpoints(G):
    # Exhaustively see every sequential eligible deletion order.
    C=eligible(G)
    if not C:return frozenset({G})
    return frozenset.union(*(endpoints(G-z) for z in C))

def ordered_triples(n,k):
    out=set()
    for a in range(0,n-2,3):
        base=7<<a
        for P in combinations(range(a+3,n),k-3):
            out.add(base|sum(1<<i for i in P))
    return frozenset(out)

def isolated_small_max(n,k):
    options=[sum(1<<i for i in x) for x in combinations(range(n),k)]
    best=0
    for M in range(1<<len(options)):
        F=frozenset(x for j,x in enumerate(options) if M>>j&1)
        G,_=rounds(F)
        assert endpoints(F)==frozenset({G})
        if not G:best=max(best,len(F))
    assert best==sum(comb(n-3*j,k-3) for j in range(1,(n-k+3)//3+1))
    print("exhaustive clone pruning",n,k,"all families",1<<len(options),"erodible max",best)

def cascade(length,t):
    base={3<<(2*i) for i in range(t)}
    core={a|b for a,b in combinations(base,2)}
    i0=2*t
    triples=[tuple(i0+3*j+i for i in range(3)) for j in range(length)]
    spike=[sum(1<<x for x in T)|(1<<(triples[j+1][0] if j+1<length else 0))
           for j,T in enumerate(triples)]
    G,steps=rounds(core|set(spike))
    assert G==core and len(steps)==length and all(len(w)==1 for w in steps)
    assert steps==[frozenset({s}) for s in spike]

def fc4_counts(n):
    q=n//4
    # Four-point weak projection has two triples and its top four-set.
    A=n%4
    return q*(2*n-4*q-3)

if __name__=="__main__":
    nonclone_explicit()
    isolated_small_max(5,3);isolated_small_max(6,4)
    for k in range(3,7):
        for n in range(k,25):
            F=ordered_triples(n,k)
            assert not rounds(F)[0]
            assert len(F)==sum(comb(n-3*j,k-3) for j in range(1,(n-k+3)//3+1))
    for L in (1,2,5,12):
        for t in (3,4):cascade(L,t)
    print("ordered triple constructions and fixed-terminal 4-uniform cascades replayed")
    for n in range(20,64):
        q=(n-7)//4
        assert fc4_counts(n)-q*(2*n-4*q-3)==[10,14,18,7][n%4]
    print("against printed q=(n-7)//4 baseline improvements", [10,14,18,7])
