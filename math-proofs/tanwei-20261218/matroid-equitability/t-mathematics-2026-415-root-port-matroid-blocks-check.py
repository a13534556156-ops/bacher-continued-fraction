"""Tanwei #415: independent subset-swap replay on graphic 2-sum trees.
Only stdlib. python3 t-mathematics-2026-415-root-port-matroid-blocks-check.py
"""
import itertools as it
import random
from fractions import Fraction as F

K4 = tuple(it.combinations(range(4),2))
def choose(n,r):
    return it.combinations(range(n),r)

class UF:
    def __init__(self,items): self.p={u:u for u in items}
    def get(self,u):
        while u!=self.p[u]:
            self.p[u]=self.p[self.p[u]]
            u=self.p[u]
        return u
    def join(self,u,v):
        u,v=self.get(u),self.get(v)
        if u==v:return False
        self.p[u]=v
        return True

def tree(edges,ids,verts):
    return len(ids)==len(verts)-1 and all(UFtrees(edges,ids,verts))
def UFtrees(edges,ids,verts):
    uf=UF(verts)
    for e in ids: yield uf.join(*edges[e])

K4_T=[frozenset(x) for x in choose(6,3) if tree(K4,x,range(4))]
def pairs(n,mode):
    if mode=="chain": return [(i-1,i) for i in range(1,n)]
    return [((i-1)//2,i) for i in range(1,n)]

class Instance:
    def __init__(self,n,k,mode,seed,overlap=False):
        self.n=n; self.adj=[{} for _ in range(n)]
        self.seams=pairs(n,mode)
        for a,b in self.seams:
            self.adj[a][b]=len(self.adj[a]);self.adj[b][a]=len(self.adj[b])
        uf=UF(it.product(range(n),range(4)))
        for a,b in self.seams:
            for i,j in zip(K4[self.adj[a][b]],K4[self.adj[b][a]]):
                uf.join((a,i),(b,j))
        self.verts=set(uf.get(x) for x in uf.p)
        self.loc=[];self.glob={};self.real=[];self.eye=[]
        rng=random.Random(seed)
        for v in range(n):
            self.real.append([]); E={}
            used=set(self.adj[v].values())
            for e,(a,b) in enumerate(K4):
                if e in used: E[(v,e,-1)]=(a,b)
                else:
                    for q in range(k//2):
                        j=(v,e,q)
                        E[j]=(a,b)
                        self.glob[j]=(uf.get((v,a)),uf.get((v,b)))
                        self.real[v].append(j)
            self.loc.append(E)
            u=next((u for u in self.adj[v] if u<v),None)
            opt=[]
            for X in K4_T:
                for Y in K4_T:
                    if not overlap and X&Y: continue
                    if u is not None:
                        p=self.adj[v][u]; q=self.adj[u][v]
                        P,Q=self.eye[u]
                        if (p in X)==(q in P) or (p in Y)==(q in Q): continue
                    opt.append((X,Y))
            self.eye.append(rng.choice(opt))
        self.init=[]
        for i in range(k):
            j,c=divmod(i,2)
            B={e for e in self.glob if e[2]==j and e[1] in self.eye[e[0]][c]}
            assert self.basis(B)
            self.init.append(B)
        if not overlap:
            assert set.union(*self.init)==set(self.glob)
            assert sum(map(len,self.init))==len(self.glob)

    def basis(self,B): return tree(self.glob,B,self.verts)

    def blocks(self,A,B,pin=None):
        n=self.n;root=pin[0] if pin is not None else 0
        fa={root:-1}; order=[root]
        for u in order:
            for v in self.adj[u]:
                if v not in fa:fa[v]=u;order.append(v)
        E=[set(L)&set(self.glob) for L in self.loc]
        rank=[3]*n; areaA=[len(E[i]&A) for i in range(n)]
        areaB=[len(E[i]&B) for i in range(n)]
        for v in reversed(order[1:]):
            u=fa[v];rank[u]+=rank[v]-1
            areaA[u]+=areaA[v];areaB[u]+=areaB[v]
        localA=[A&x for x in E];localB=[B&x for x in E]
        for v in order[1:]:
            u=fa[v];p=(v,self.adj[v][u],-1);q=(u,self.adj[u][v],-1)
            for area,local in ((areaA,localA),(areaB,localB)):
                cut=rank[v]-area[v]
                assert cut in (0,1)
                if cut:local[v].add(p)
                else:local[u].add(q)
        L=[];at={}
        for v in order:
            P,Q=localA[v],localB[v]
            assert tree(self.loc[v],P,range(4)) and tree(self.loc[v],Q,range(4))
            X,Y=P-Q,Q-P
            if not X:continue
            t=pin if v==root else (v,self.adj[v][fa[v]],-1)
            if t not in X|Y:t=min(X)
            a,b=next((a,b) for a,b in it.product(sorted(X),sorted(Y))
                     if t in (a,b) and tree(self.loc[v],P-{a}|{b},range(4))
                     and tree(self.loc[v],Q-{b}|{a},range(4)))
            for x,y in (({a},{b}),(X-{a},Y-{b})):
                if not x:continue
                assert len(x)==len(y)<=2
                for e in x|y:at[e]=len(L)
                L.append((x,y))
        uf=UF(range(len(L)))
        for a,b in self.seams:
            t=(a,self.adj[a][b],-1);p=(b,self.adj[b][a],-1)
            assert (t in at)==(p in at)
            if t in at:assert uf.join(at[t],at[p])
        out={}
        for i,(X,Y) in enumerate(L):
            x,y=out.setdefault(uf.get(i),(set(),set()))
            x.update(e for e in X if e[2]>=0)
            y.update(e for e in Y if e[2]>=0)
        assert all(0<len(x)==len(y)<=2 for x,y in out.values())
        assert set().union(*(x for x,y in out.values()))==A-B
        assert set().union(*(y for x,y in out.values()))==B-A
        if pin is not None:
            assert any(pin in x|y and len(x)==1 for x,y in out.values())
        return list(out.values())

def linmove(rows,n):
    """Null vector with nonzero free entry; all arithmetic exact."""
    M=[list(map(F,row)) for row in rows]
    piv=[]
    for j in range(n):
        i=next((i for i in range(len(piv),len(M)) if M[i][j]),None)
        if i is None:continue
        k=len(piv);M[k],M[i]=M[i],M[k]
        c=M[k][j];M[k]=[x/c for x in M[k]]
        for i in range(len(M)):
            if i!=k and M[i][j]:
                c=M[i][j];M[i]=[a-c*b for a,b in zip(M[i],M[k])]
        piv.append(j)
    if len(piv)==n:return None
    free=next(j for j in range(n) if j not in piv)
    v=[F(0)]*n;v[free]=F(1)
    for i,j in enumerate(piv):v[j]=-M[i][free]
    return v

def rounded(D,d,b,method):
    # Group half-split uses sparsity; two-base midpoint uses energy.
    n=len(D); x=[F(1,2)]*n
    while (I:=[i for i in range(n) if 0<x[i]<1]):
        if method=="energy":J=list(range(d))
        else:J=[j for j in range(d) if sum(abs(D[i][j]) for i in I)>2*b]
        v=linmove([[D[i][j] for i in I] for j in J],len(I))
        if v is None:break
        t=min((1-x[i])/q if q>0 else -x[i]/q for i,q in zip(I,v) if q)
        for i,q in zip(I,v):x[i]+=t*q
    I=[i for i in range(n) if 0<x[i]<1]
    if method=="energy":
        assert len(I)<=d
        target=[sum(row[j] for row in D)*F(1,2) for j in range(d)]
        diff=[F(0)]*d
        for i in I:
            options=[sum((diff[j]+(z-x[i])*D[i][j])**2 for j in range(d)) for z in (0,1)]
            z=options.index(min(options))
            diff=[diff[j]+(z-x[i])*D[i][j] for j in range(d)]
            x[i]=F(z)
        assert sum(z*z for z in diff)<=F(d*b*b,2)
        assert diff==[sum(x[i]*D[i][j] for i in range(n))-target[j] for j in range(d)]
    else:
        assert not I
        assert all(abs(sum((x[i]-F(1,2))*D[i][j] for i in range(n)))<=2*b
                   for j in range(d))
    return [i for i,v in enumerate(x) if v==1]

def counts(A,lab,d):
    z=[0]*d
    for e in A:z[lab[e]]+=1
    return z
def diffvec(x,y,lab,d):
    return [a-b for a,b in zip(counts(y,lab,d),counts(x,lab,d))]
def swap(A,B,L,I):
    x=set().union(*(L[i][0] for i in I)); y=set().union(*(L[i][1] for i in I))
    return A-x|y, B-y|x

def dyadic(P,m,lab,d):
    if len(P)==1:return P
    left=[];right=[];D=[];L=[];cuts=[0]
    for i in range(0,len(P),2):
        Z=m.blocks(P[i],P[i+1]);L.append(Z)
        D.extend(diffvec(x,y,lab,d) for x,y in Z);cuts.append(len(D))
    I=set(rounded(D,d,2,"sparse"))
    for i,Z in enumerate(L):
        a,b=swap(P[2*i],P[2*i+1],Z,
                 [j-cuts[i] for j in range(cuts[i],cuts[i+1]) if j in I])
        assert m.basis(a) and m.basis(b);left.append(a);right.append(b)
    return dyadic(left,m,lab,d)+dyadic(right,m,lab,d)

def optimize(P,m,lab,d):
    P=list(P); steps=0
    while True:
        V=[counts(A,lab,d) for A in P]
        hot=next(((i,j) for i,j in choose(len(P),2)
                  if sum((a-b)**2 for a,b in zip(V[i],V[j]))>8*d),None)
        if hot is None:return P,steps
        i,j=hot;A,B=P[i],P[j];L=m.blocks(A,B)
        D=[diffvec(x,y,lab,d) for x,y in L]
        P[i],P[j]=swap(A,B,L,rounded(D,d,2,"energy"))
        assert m.basis(P[i]) and m.basis(P[j])
        assert sum(a*a for a in counts(P[i],lab,d)+counts(P[j],lab,d))<sum(
            a*a for a in V[i]+V[j])
        steps+=1


def johnson_checks():
    rng=random.Random(4151);cases=0
    for r in range(2,10):
        for trial in range(10):
            cut=[0]+[i for i in range(1,r) if rng.randrange(2)]+[r]
            F=[(frozenset(range(a,b)),frozenset(range(r+a,r+b)))
               for a,b in zip(cut,cut[1:])]
            words=[]
            for z in it.product(range(2),repeat=len(F)):
                words.append((z,frozenset().union(*(G[v] for G,v in zip(F,z)))))
            pack=[]
            for z,S in words:
                assert sum(len(S-T)<=2 for _,T in words)<=r*r
                for w,T in words:
                    assert len(S-T)==sum(len(G[0]) for G,i,j in zip(F,z,w) if i!=j)
                if all(len(S-T)>2 for T in pack):pack.append(S)
            assert len(pack)*r*r>=len(words)
            cases+=1
    # A sufficient entirely integer version of the probability estimates:
    # If 2^m >= r^6 and ln(2r) < (3/4) ceil(log_2(2r)), compare exponents.
    bounds=0
    for r in [128,129,256,512,1000,10000,100000]:
        # Avoid floating log: use the smallest m such that 2^m >= r^6.
        m=(r**6-1).bit_length()
        if m<=r:
            assert (1<<m)>=r**6
            assert r>=12*((2*r-1).bit_length())
            bounds+=1
    print("Johnson-cube distance / greedy packing cases",cases,"integer threshold checks",bounds)


def sparse_paving_upper_checks():
    rng=random.Random(4152); total=0
    for r in (9,18,40,80,160):
        A=frozenset(range(r));B=frozenset(range(r,2*r))
        t=r-1
        # floor(log_2((t+2)/4)), floored at 1.
        m=max(1,(t+2).bit_length()-3)
        sizes=[t//m+(j<t%m) for j in range(m)]
        assert sum(sizes)==t and 4*(2**m-2)<t+2
        for c in range(12):
            # All forbidden sets in one modular-sum class are Johnson independent.
            # A and B are explicitly excluded from the forbidden set.
            def good(X):return X in (A,B) or sum(X)%(2*r)!=c
            pin=c%r
            b=next(b for b in sorted(B) if good(A-{pin}|{b}) and good(B-{b}|{pin}))
            X=sorted(A-{pin});Y=sorted(B-{b})
            for attempt in range(100):
                rng.shuffle(X);rng.shuffle(Y)
                L=[({pin},{b})];start=0
                for z in sizes:
                    L.append((set(X[start:start+z]),set(Y[start:start+z])))
                    start+=z
                if all(good(swap(A,B,L,I)[0])
                       for j in range(len(L)+1) for I in it.combinations(range(len(L)),j)):
                    assert max(map(lambda xy:len(xy[0]),L))==(t+m-1)//m
                    total+=1;break
            else:raise RuntimeError("seeded test did not find a valid cube")
    print("sparse-paving pinned cube positive controls",total)

def main():
    johnson_checks()
    sparse_paving_upper_checks()
    rng=random.Random(415)
    checks=0; active_checks=0
    for n,k,mode,overlap in [(1,2,"chain",False),(4,2,"chain",False),
                             (7,2,"tree",False),(31,2,"tree",False),
                             (101,2,"chain",False),(20,2,"tree",True),
                             (41,2,"chain",True),(15,6,"tree",False)]:
        for seed in range(3):
            m=Instance(n,k,mode,seed,overlap)
            A,B=(m.init[0],m.init[1]) if k==2 else (m.init[0],m.init[2])
            if overlap:
                assert A&B and A^B
                active_checks+=1
            for pin in [None]+sorted(A^B)[:4]:
                L=m.blocks(A,B,pin)
                subsets=(it.chain.from_iterable(it.combinations(range(len(L)),j)
                           for j in range(len(L)+1)) if len(L)<=10 else
                           ([i for i in range(len(L)) if rng.randrange(2)] for _ in range(40)))
                for I in subsets:
                    a,b=swap(A,B,L,I)
                    assert m.basis(a) and m.basis(b)
                    assert a|b==A|B and a&b==A&B
                    checks+=1
    A={0,3,5};B={1,2,4}
    compat={a:{b for b in B if tree(K4,A-{a}|{b},range(4))
                    and tree(K4,B-{b}|{a},range(4))} for a in A}
    assert compat[0]==compat[5]=={2}
    print("swap subset checks",checks,"overlapping-pair instances",active_checks,"K4 twin pins",compat)
    for n,k,mode,seed in [(31,4,"tree",7),(21,8,"chain",16),(30,6,"tree",5)]:
        m=Instance(n,k,mode,seed);d=5
        even=set().union(*m.init[::2]);lab={e:0 if e in even else rng.randrange(1,d) for e in sorted(m.glob)}
        if k in (4,8):P=dyadic(m.init,m,lab,d);steps="dyadic"
        else:P,steps=optimize(m.init,m,lab,d)
        assert all(m.basis(A) for A in P)
        assert set.union(*P)==set(m.glob) and sum(map(len,P))==len(m.glob)
        avg=[F(sum(row[j] for row in map(lambda A:counts(A,lab,d),P)),k) for j in range(d)]
        err=max(abs(a-b) for A in P for a,b in zip(counts(A,lab,d),avg))
        if k in (4,8):assert err <= 8*(1-F(1,k))
        else:assert err**2 <= 8*d*(1-F(1,k))**2
        print("multigroup",n,k,len(m.glob),steps,"max dev",err)

if __name__=="__main__":
    main()
