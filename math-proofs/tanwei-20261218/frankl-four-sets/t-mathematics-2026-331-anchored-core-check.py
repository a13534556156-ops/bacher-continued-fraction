"""TV #331 anchored two-coordinate core, exact graph checks, entropy certificate."""
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from itertools import combinations

@lru_cache(None)
def logred(x):
    t=(x-1)/(x+1);u=t*t;p=t;s=Q(0)
    for i in range(32):
        s+=2*p/(2*i+1);p*=u
    return s,s+2*p/(65*(1-u))

@lru_cache(None)
def logI(x):
    x=Q(x)
    if x<1:
        l,h=logI(1/x);return -h,-l
    e=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    y=x/(2**e)
    while y>2:y/=2;e+=1
    G=1<<64;z=y*G;lo=z.numerator//z.denominator;hi=-((-z.numerator)//z.denominator)
    a,b=logred(Q(lo,G))[0],logred(Q(hi,G))[1]
    c,d=logred(Q(2))
    return a+e*c,b+e*d

def plus(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(a,x):return (a*x[0],a*x[1]) if a>=0 else (a*x[1],a*x[0])
def sumI(L):
    r=(Q(0),Q(0))
    for x in L:r=plus(r,x)
    return r
def kl(P,U):
    return sumI(mul(p,logI(p/u)) for p,u in zip(P,U) if p)
def h(p):
    return sumI(mul(-x,logI(x)) for x in (p,1-p) if x)
D2=kl([Q(1,4),Q(3,4)],[Q(1,2)]*2)
D3=kl([Q(1,9),Q(3,9),Q(5,9)],[Q(1,3)]*3)
AA=plus(logI(Q(2)),D2)
BB=plus(logI(Q(3,2)),sub(D3,D2))
assert 0<BB[0]<BB[1]<AA[0]<AA[1]<2*BB[0]
assert D2[1]<D3[0] and D3[1]<2*D2[0]
kap=sub(D3,(Q(0),Q(0)))[0]/logI(Q(3))[1]
assert kap>Q(".1472")
assert D2[0]/logI(Q(2))[1] >D3[1]/logI(Q(3))[0]
assert Q(2807169,6944990)+Q(1796669,6944990)*(
  Q(16,25)*kap-logI(Q(2))[1]/logI(Q(10**9))[0])>Q(".4199")
c0=Q(8,81)
assert Q(2807169,6944990)+Q(1796669,6944990)*Q(16,25)*kap*c0/(c0+logI(Q(2))[1])>Q(".4072")

def allmatch(S,E):
    if not S:
        yield ()
        return
    i=min(S)
    R=S-{i}
    yield from allmatch(R,E)
    for j in R:
        if (i,j) in E:
            for t in allmatch(R-{j},E):yield ((i,j),)+t

def match_exact(V,E,blossom=False):
    if blossom:
        # Optional polynomial backend; not required by replay.
        import networkx as nx
        g=nx.Graph();g.add_nodes_from(V)
        for (i,j),w in E.items():g.add_edge(i,j,weight=w)
        return tuple(sorted(tuple(sorted(e)) for e in nx.max_weight_matching(g,maxcardinality=True)))
    neigh={i:set() for i in V}
    for i,j in E:neigh[i].add(j);neigh[j].add(i)
    todo=set(V);out=()
    while todo:
        a=todo.pop();W={a};stack=[a]
        while stack:
            x=stack.pop()
            for y in neigh[x]&todo:
                todo.remove(y);W.add(y);stack.append(y)
        @lru_cache(None)
        def dp(S):
            if not S:return (0,0,())
            i=min(S);R=S-{i}
            best=dp(R)
            for j in R&neigh[i]:
                e=(min(i,j),max(i,j));a,b,c=dp(R-{j})
                cand=(a+1,b+E[e],(e,)+c)
                if cand>best:best=cand
            return best
        out+=dp(frozenset(W))[2]
    return tuple(sorted(out))

def anchor_graph(F,m,A):
    V={i for i in range(m) if not (A>>i)&1}
    active={i for i in V if A|(1<<i) in F}
    E={}
    for i,j in combinations(sorted(V),2):
        if A|(1<<i)|(1<<j) in F:
            b=(i in active)+(j in active)
            if b<2:E[i,j]=1-b
    return V,active,E

def stats(N,c,E,H):
    x=sum(E[e] for e in H);y=len(H)-x
    a=c+x-y;b=y;M=2**a*3**b
    beta=Q(M*M,N*N);DG=plus(mul(a,D2),mul(b,D3))
    L=sumI((mul(beta,DG),mul(beta,logI(Q(M,N))),mul(1-beta,logI(1-beta)) if beta<1 else (0,0)))
    return M,DG,L,x,y

def verify_anchor(F,m,A,globalcheck=True):
    V,W,E=anchor_graph(F,m,A)
    H=match_exact(V,E)
    out=stats(len(F),len(W),E,H)
    if globalcheck:
        for T in allmatch(V,E):
            S=stats(len(F),len(W),E,T)
            # Coverage dominates; D_G+ln(M) dominates by exchange.
            assert out[0]>=S[0]
            a=plus(out[1],logI(Q(out[0])));b=plus(S[1],logI(Q(S[0])))
            assert a[1]>=b[0]
            assert max(0,out[2][1])>=max(0,S[2][0])
    return H,out

def check_graphs(m):
    total=0;V=set(range(m))
    for bit in range(1<<m):
        W={i for i in V if bit>>i&1}
        pos=[(i,j) for i,j in combinations(sorted(V),2) if i not in W or j not in W]
        for q in range(1<<len(pos)):
            E={e:int(e[0] not in W and e[1] not in W) for j,e in enumerate(pos) if q>>j&1}
            H=match_exact(V,E)
            def pars(A):
                x=sum(E[e] for e in A);y=len(A)-x
                return x,y
            x,y=pars(H)
            for A in allmatch(V,E):
                i,j=pars(A)
                assert Q(2)**x*Q(3,2)**y>=Q(2)**i*Q(3,2)**j
                assert plus(mul(x,AA),mul(y,BB))[1]>=plus(mul(i,AA),mul(j,BB))[0]
            total+=1
    print("graphs, arbitrary two-type inputs",m,total)

def prime_blocks(G,m):
    # G generates by arbitrary finite unions (empty union admitted).
    parents=list(range(m))
    def root(i):
        while parents[i]!=i:i=parents[i]
        return i
    mins=[[] for _ in range(m)]
    for R in sorted(set(G),key=lambda x:(x.bit_count(),x)):
        for i in range(m):
            if R>>i&1 and not any(S&R==S for S in mins[i]):
                mins[i].append(R)
                for j in range(m):
                    if R>>j&1:parents[root(j)]=root(i)
    return tuple(sorted(tuple(j for j in range(m) if root(j)==r) for r in set(map(root,range(m)))))

def union_of_disjoint_factor(L,d,k):
    F=[0]
    for i in range(k):F=[a|(b<<(d*i)) for a in F for b in L]
    return set(F)
def true_KL(F):
    n=len(F);c=Counter(x|y for x in F for y in F)
    assert c.keys()==F
    return kl([Q(c[x],n*n) for x in F],[Q(1,n)]*n)
def controls():
    # The selector is independent of the two other bits individually,
    # but the finite relation has a single genuine prime block.
    sel={0,1,3,5,6,7}
    assert prime_blocks(sel,3)==((0,1,2),)
    p=lambda s:Q(sum(x&s==s for x in sel),len(sel))
    assert p(1)*p(2)==p(3) and p(1)*p(4)==p(5)
    a=union_of_disjoint_factor((0,3),2,4)
    assert prime_blocks({0,3,12,48,192},8)==((0,1),(2,3),(4,5),(6,7))
    assert verify_anchor(a,8,0)[1][0]==len(a)
    b={x for x in range(16)}|{(1<<6)|15|(x<<4) for x in range(4)}
    c={x for x in range(256)}
    paired={sum(((x>>i)&1)*(3<<(2*i)) for i in range(8)) for x in c}
    m=8;k=7;A=sum(1<<(2*i) for i in range(m));R=A<<1
    for i in range(m):paired.add(A|(R^(1<<(2*i+1))));paired.add(R|(A^(1<<(2*i))))
    bad=union_of_disjoint_factor((1,2,3),2,4)
    for tag,F,dim,M in (("selector",sel,3,None),("absorber",b,7,16),
                             ("paired",paired,16,256),("no-bottom",bad,8,16)):
        h=[]
        for A in F:
            _,r=verify_anchor(F,dim,A,dim<=8)
            h.append(r)
        if M is not None:assert max(o[0] for o in h)==M
        true=true_KL(F)
        low=max(max(0,o[2][0]) for o in h)
        assert low<=true[1]
        print(tag,len(F),"best M",max(o[0] for o in h),"certificate",float(low),"true KL",float(true[0]))
    # A 16-bit lower cube, 12 high-payload bits and a unique high marker.
    b=stats(2**16+2**12,16,{},())
    print("absorber symbolic 2^16+2^12, coverage",Q(b[0],2**16+2**12),"KL certificate",float(b[2][0]))
if __name__=="__main__":
    check_graphs(4);check_graphs(5);controls()
