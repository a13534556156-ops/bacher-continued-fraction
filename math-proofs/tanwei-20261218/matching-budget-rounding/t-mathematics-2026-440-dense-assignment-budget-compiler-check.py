#!/usr/bin/env python3
"""TV #440: exact integer robust-budget compiler for dense assignment graphs."""
from itertools import permutations, combinations
from fractions import Fraction as F
from random import Random

def min_matching(C):
    n=len(C); s=2*n; t=s+1; g=[[] for _ in range(2*n+2)]
    def add(i,j,w):
        a=[j,w,1,len(g[j])]
        b=[i,-w,0,len(g[i])]
        g[i].append(a); g[j].append(b)
        return a
    edges={}
    for i in range(n):
        add(s,i,0);add(n+i,t,0)
        for j in range(n):
            if C[i][j] is not None: edges[i,j]=add(i,n+j,C[i][j])
    for _ in range(n):
        d=[None]*len(g); pre=[None]*len(g); d[s]=0
        for __ in range(len(g)-1):
            ch=False
            for u,adj in enumerate(g):
                if d[u] is None: continue
                for e in adj:
                    v,w,cap,_=e
                    if cap and (d[v] is None or d[v]>d[u]+w):
                        d[v]=d[u]+w; pre[v]=(u,e); ch=True
            if not ch: break
        assert pre[t] is not None
        u=t; k=0
        while u!=s:
            v,e=pre[u]; e[2]=0;g[u][e[3]][2]=1;u=v;k+=1
            assert k<len(g)
    p=[None]*n
    for (i,j),e in edges.items():
        if e[2]==0:
            assert p[i] is None
            p[i]=j
    assert sorted(p)==list(range(n))
    return tuple(p)

def reduced(C,p):
    n=len(C)
    W=[[None if C[i][p[j]] is None else C[i][p[j]]-C[i][p[i]] for j in range(n)] for i in range(n)]
    d=[0]*n
    for _ in range(n-1):
        changed=False
        for i,row in enumerate(W):
            for j,w in enumerate(row):
                if w is not None and d[j]>d[i]+w:
                    d[j]=d[i]+w; changed=True
        if not changed: break
    R=[[None if w is None else w+d[i]-d[j] for j,w in enumerate(row)] for i,row in enumerate(W)]
    assert all(w is None or w>=0 for row in R for w in row)
    return R,d

def star_or_cycle(C,p):
    R,d=reduced(C,p)
    n=len(C); deg=min([sum(w is not None for w in row) for row in R]+[sum(R[i][j] is not None for i in range(n)) for j in range(n)])
    assert deg==n or 2*deg-n>=4
    def route(u,v,avoid):
        if R[u][v] is not None: return []
        return [next(x for x in range(n) if x not in avoid and R[u][x] is not None and R[x][v] is not None)]
    pos=[(i,j) for i,row in enumerate(R) for j,r in enumerate(row) if r]
    heavy=next(((i,j) for i,j in pos if R[i][j]>=2),None)
    if heavy:
        a,b=heavy
        return [a,b]+route(b,a,{a,b}),R
    if len({i for i,j in pos})<=1 or len({j for i,j in pos})<=1: return [],R
    a,b=pos[0]
    y=next(((i,j) for i,j in pos if i!=a and j!=b),None)
    if y is None:
        ea=next((i,j) for i,j in pos if i==a and j!=b)
        y=next((i,j) for i,j in pos if i!=a and j==b)
        a,b=ea
    c,d0=y
    if b==c and d0==a: return [a,b],R
    if d0==a: a,b,c,d0=c,d0,a,b
    if b==c: return [a,b,d0]+route(d0,a,{a,b,d0}),R
    assert len({a,b,c,d0})==4
    X=route(b,c,{a,b,c,d0})
    Y=route(d0,a,{a,b,c,d0,*X})
    return [a,b]+X+[c,d0]+Y,R

def val(C,p): return sum(C[i][j] for i,j in enumerate(p))
def verify(C,p,cyc,R):
    n=len(C)
    assert all(R[i][i]==0 for i in range(n))
    if not cyc:
        pos=[(i,j) for i in range(n) for j in range(n) if R[i][j]]
        assert all(R[i][j]==1 for i,j in pos)
        assert len({i for i,j in pos})<=1 or len({j for i,j in pos})<=1
        return 0
    assert len(set(cyc))==len(cyc) and 2<=len(cyc)<=6
    q=list(p)
    for u,v in zip(cyc,cyc[1:]+cyc[:1]):
        q[u]=p[v]; assert R[u][v] is not None
    assert sorted(q)==list(range(n))
    a,b=val(C,p),val(C,q); g=b-a
    assert g>=2
    B=b-1
    tp=F(B-a,g)
    assert tp>=F(1,2) and tp<1 and a*(1-tp)+b*tp==B
    W={(i,p[i]) for i in range(n)} | {(i,q[i]) for i in range(n)}
    W.remove((cyc[0],p[cyc[0]]))
    assert sum((i,j) in W for i,j in enumerate(p))==n-1
    assert sum((i,j) in W for i,j in enumerate(q))==n
    return len(cyc)

def one_cycle(p,q):
    n=len(p); rel={p[i]:i for i in range(n)}
    a=[i for i in range(n) if p[i]!=q[i]]
    if not a:return 0
    m=a[0];k=1; u=rel[q[m]]
    while u!=m:
        k+=1;u=rel[q[u]]
    return k if k==len(a) else 0


def compile_budget(C,B=None):
    """Compile a robust quota for one job; otherwise output an explicit bad quota.

    C is a square matrix of integers, with None for forbidden cells.
    B may be None (structural certification) or an integer.
    The failure certificate concerns its returned witness_budget, not necessarily B.
    """
    n=len(C)
    if not n or any(len(row)!=n for row in C):
        raise ValueError("costs must be a nonempty square matrix")
    if any(w is not None and type(w) is not int for row in C for w in row) or (B is not None and type(B) is not int):
        raise ValueError("costs and budgets must be integers")
    deg=min([sum(w is not None for w in row) for row in C]+[sum(C[i][j] is not None for i in range(n)) for j in range(n)])
    if deg!=n and 2*deg-n<4:
        raise ValueError("outside the certified density range")
    p=min_matching(C)
    cyc,R=star_or_cycle(C,p)
    verify(C,p,cyc,R)
    z=val(C,p)
    if not cyc:
        marked=[(i,p[j]) for i in range(n) for j in range(n) if R[i][j]]
        status="unrestricted" if B is not None and B>=z+bool(marked) else "compile"
        if B is not None and B<z: status="infeasible"
        return {"robust":True,"baseline":z,"marked_cells":marked,"status":status,
                "delete":marked if status=="compile" and B==z else []}
    q=list(p)
    for a,b in zip(cyc,cyc[1:]+cyc[:1]): q[a]=p[b]
    zq=val(C,q)
    gain=zq-z
    reward=(set(enumerate(p))|set(enumerate(q)))-{(cyc[0],p[cyc[0]])}
    return {"robust":False,"min_matching":p,"cycle_matching":q,"cycle_rows":cyc,
            "witness_budget":zq-1,"min_cost":z,"cycle_cost":zq,
            "mixture_fraction":str(F(gain-1,gain)),"exact_integer_profit":n-1,
            "lp_profit_lower_bound":str(F(n-1)+F(gain-1,gain)),"one_profit_cells":sorted(reward)}

def audit():
    n=4
    P=list(permutations(range(n)))
    Pm=[sum(1<<(i*n+j) for i,j in enumerate(p)) for p in P]
    adj=[(i,j,k) for i,j in combinations(range(len(P)),2) if (k:=one_cycle(P[i],P[j]))]
    hist=[0]*5
    for mask in range(1<<(n*n)):
        v=[(mask&m).bit_count() for m in Pm]
        need=min((k for i,j,k in adj if abs(v[i]-v[j])>=2),default=0)
        assert (need==0)==(max(v)-min(v)<=1)
        hist[need]+=1
    assert all(hist[k] for k in (0,2,3,4))
    R22=sum(1<<(i*n+j) for i in (0,1) for j in (0,1))
    v=[(R22&m).bit_count() for m in Pm]
    assert min(k for i,j,k in adj if abs(v[i]-v[j])>=2)==4

    # Connected sparse counterexample; every allowed edge occurs in some perfect matching.
    E={(0,0),(0,2),(0,3),(1,0),(1,1),(1,2),(2,1),(2,2),(3,0),(3,3)}
    X={(0,3),(2,1)}
    ix=[i for i,p in enumerate(P) if all((j,c) in E for j,c in enumerate(p))]
    assert set().union(*[{(j,c) for j,c in enumerate(P[i])} for i in ix])==E
    bycost={i:sum((j,c) in X for j,c in enumerate(P[i])) for i in ix}
    assert sorted(bycost.values())==[0,1,1,1,2]
    assert all(abs(bycost[i]-bycost[j])<=1 for i,j,k in adj if i in bycost and j in bycost)

    rng=Random(440)
    curated=[[0]*8 for _ in range(8)]
    for i,j in ((1,2),(3,0),(3,4)): curated[i][j]=None
    for i,j in ((0,1),(2,3)): curated[i][j]=1
    cy,R=star_or_cycle(curated,tuple(range(8)))
    assert verify(curated,tuple(range(8)),cy,R)==6
    Ctests=[curated]
    for k in range(90):
        n=rng.randint(6,11); d=rng.randint(0,(n-4)//2)
        miss=[0]*n
        for _ in range(d):
            a=list(range(n)); rng.shuffle(a)
            for i,j in enumerate(a):
                if i!=j: miss[i]|=1<<j
        bias1=[rng.randint(-4,4) for _ in range(n)]
        bias2=[rng.randint(-4,4) for _ in range(n)]
        j0=rng.randrange(n); bitset=rng.randrange(1<<n)
        mode=k%3
        def w(i,j):
            if mode==0:return int(i==j0 and bitset>>j&1)
            if mode==1:return int(j==j0 and bitset>>i&1)
            return rng.randint(-3,3)
        Ctests.append([[None if miss[i]>>j&1 else w(i,j)+bias1[i]+bias2[j] for j in range(n)] for i in range(n)])
    ncert=0; lengths={}
    for h,C in enumerate(Ctests):
        p=min_matching(C)
        cyc,RR=star_or_cycle(C,p)
        length=verify(C,p,cyc,RR)
        lengths[length]=lengths.get(length,0)+1
        if h<18 and len(C)<=9:
            vals=[val(C,q) for q in permutations(range(len(C))) if all(C[i][j] is not None for i,j in enumerate(q))]
            assert min(vals)==val(C,p)
            assert (max(vals)-min(vals)<=1)==(length==0)
            ncert+=1
    print("K4,4 all binary masks; histogram by shortest witness in exchange rows (0=none)",hist)
    print("dense tests, cycle length counted in exchanges (0 means compile):",sorted(lengths.items()))
    print("exact small-n assignment enumeration controls:",ncert)
    print("sparse connected control: costs 0,1,1,1,2, no bad edge crossing at quota 1")


if __name__=="__main__":
    import json, sys
    if len(sys.argv)==1:
        audit()
    elif len(sys.argv)==2:
        if sys.argv[1]=="-":
            data=json.load(sys.stdin)
        else:
            with open(sys.argv[1],encoding="utf-8") as source:
                data=json.load(source)
        print(json.dumps(compile_budget(data["costs"],data.get("budget")),indent=2))
    else:
        raise SystemExit("usage: check.py [case.json|-]")
