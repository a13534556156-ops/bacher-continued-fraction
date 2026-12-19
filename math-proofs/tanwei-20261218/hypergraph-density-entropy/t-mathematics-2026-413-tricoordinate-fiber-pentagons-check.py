"""Tanwei #413: exact graph traces, local Gram bounds, and voltage anti-control."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random


def mask(i,r):
    return tuple(x for j,x in enumerate(r) if j!=i)


def build(ns,fs,b,R,mode,seed=0):
    assert all(f%b==0 for f in fs)
    sp=tuple(f//b for f in fs)
    V=[]
    F={}
    for i in range(3):
        for x in product(*(range(ns[j]) for j in range(3) if j!=i)):
            F[i,x]=list(range(len(V),len(V)+fs[i]))
            V.extend([(i,x)]*fs[i])
    cells={}
    adj=[set() for _ in V]
    rng=Random(seed)
    for r in sorted(R):
        f=[]
        for i in range(3):
            fiber=F[i,mask(i,r)]
            if mode=="oa":
                assert fs[i] % (b*b)==0 and ns[i]<=b
                vals=[(u+r[i]*v)%b for _ in range(fs[i]//(b*b))
                      for u,v in product(range(b),repeat=2)]
            elif mode=="voltage":
                assert b==2
                off=(r[0]*r[2])%2 if i==0 else 0
                # type 0=YZ, type 1=XZ, type 2=XY
                vals=[int((a+off)%b) for a in range(b) for _ in range(sp[i])]
            else:
                vals=[a for a in range(b) for _ in range(sp[i])]
                rng.shuffle(vals)
            by=[[] for _ in range(b)]
            for u,t in zip(fiber,vals):by[t].append(u)
            assert all(len(m)==sp[i] for m in by)
            f.append(by)
            cells[i,r]=vals
        for i,j in combinations(range(3),2):
            for a in range(b):
                for x,y in product(f[i][a],f[j][a]):
                    assert y not in adj[x]
                    adj[x].add(y);adj[y].add(x)
    return V,F,adj,cells


def ordinary_trace(A,l):
    acc=0
    for root in range(len(A)):
        c={root:1}
        for _ in range(l):
            n=Counter()
            for u,w in c.items():
                for v in A[u]:n[v]+=w
            c=n
        acc+=c[root]
    return acc


def base_trace(E):
    adj=defaultdict(set)
    for x,y in E:adj[x].add(y)
    return sum(len(a&b)**2 for a,b in product(adj.values(),repeat=2))


def slice_check(ns,fs,b,R,G,C,axis,value):
    sp=tuple(f//b for f in fs)
    arm1,arm2=[i for i in range(3) if i!=axis]
    rs=[r for r in R if r[axis]==value]
    E=[(r[arm1],r[arm2]) for r in rs]
    Q=base_trace(E)
    bags1=[G[arm1,mask(arm1,r)] for r in rs]
    bags2=[G[arm2,mask(arm2,r)] for r in rs]
    Aset=set(sum(bags1,[])); Bset=set(sum(bags2,[]))
    links={u:adj[u]&Bset for u in Aset}
    lsum=sum(len(links[u]&links[v])**2 for u,v in product(links,repeat=2))
    norm=(sp[arm1]*sp[arm2])**2
    gap=Fraction(lsum,norm)-Q-len(E)*(b-1)
    assert gap>=0
    P=Fraction(0)
    for i in [arm1,arm2]:
        faces=defaultdict(list)
        for r in rs:faces[mask(i,r)].append(r)
        for group in faces.values():
            for r,t in combinations(group,2):
                h=Counter(zip(C[i,r],C[i,t]))
                P+=sum(Fraction(n*n,sp[i]**2) for n in h.values())-1
    assert gap>=P>=0
    assert (gap==0)==(P==0)
    return (lsum*sp[axis],(Q+len(E)*(b-1))*norm*sp[axis])


def replay(ns,fs,b,R,mode,seed=0,expected=None):
    global adj
    V,G,adj,C=build(ns,fs,b,R,mode,seed)
    ob=(ordinary_trace(adj,3),ordinary_trace(adj,5))
    sp=tuple(f//b for f in fs)
    parts=[slice_check(ns,fs,b,R,G,C,i,a) for i in range(3) for a in range(ns[i])]
    opt=10*sum(y for _,y in parts)
    assert ob==(6*len(R)*b*prod(sp),10*sum(x for x,_ in parts))
    assert ob[1]>=opt and (mode!="oa" or ob[1]==opt)
    if expected:assert ob[1]==expected
    print(mode,ns,fs,"vertices",len(V),"traces",*ob,"min",opt)
    return V,G,adj,C


def anti():
    ns=(2,2,2); fs=(4,4,4); R=set(product(range(2),repeat=3))
    replay(ns,fs,2,R,"oa",expected=38400)
    V,G,A,C=replay(ns,fs,2,R,"voltage",expected=56320)
    # For a fixed y, all four-distinct-base-roles rectangles have been killed.
    for y in range(2):
        X0=G[2,(0,y)]; X1=G[2,(1,y)]
        Y0=set(G[0,(y,0)]); Y1=set(G[0,(y,1)])
        assert all(not (A[a]&A[b]&Y0 and A[a]&A[b]&Y1) for a,b in product(X0,X1))


def main():
    anti()
    replay((2,2,2),(4,4,4),2,set(product(range(2),repeat=3))-{(1,1,1)},"scramble",31)
    ns=(2,3,2)
    R=set(product(*(range(n) for n in ns)))-{(1,2,1),(0,0,1),(1,1,0)}
    replay(ns,(9,18,9),3,R,"oa")
    replay(ns,(9,18,9),3,R,"scramble",47)
    print("five exact finite trace / slice-spectrum / overlap-defect cross-checks")

if __name__=="__main__":
    main()
