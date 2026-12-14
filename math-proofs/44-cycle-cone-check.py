"""Exact small checks for T44, not used as an assumption in the proof.
Python 3.10+, stdlib. Coordinates are y_2,...,y_(2m).
Checks all H rows, one strict witness per facet, doubly extreme forcing,
all ordinary extreme rays through m=5, and graphs through six vertices.
"""
from itertools import combinations
from math import gcd,prod
from fractions import Fraction as Q

def rows(m):
    if m==1: return {('base',):{2:1}}
    R={('zero',):{3:1},('first',):{4:1,2:-1},
       ('end',):{2*m-2:m,2*m:1-m}}
    for e in range(4,2*m,2):
        R['convex',e]={e-2:1,e:-2,e+2:1}
    for n in range(3,2*m,2):
        R['mid',n]={n-1:1,n:-2,n+1:1}
        if n+2>=2*m: continue
        R['inc',n]={n:-1,n+2:1}
        for e in range(2,n,2):
            R['mix',n,e]={e:2,n:-(n+2-e),n+2:n-e}
    return R

def active(R,v):
    s={k:sum(v[i]*c for i,c in row.items()) for k,row in R.items()}
    assert min(s.values())>=0, (v,s)
    return {k for k,x in s.items() if not x}

def ray(m,c,a,b):
    return {k:(0 if k%2 and k<c else a*k+b) for k in range(2,2*m+1)}

def unique_max_witness(R,v):
    """Every w<=v attaining the chosen coordinate must equal v.
    Saturated inequalities propagate fixed coordinates, no LP solver."""
    S=active(R,v)
    for seed in v:
        T={i for i in v if not v[i]}|{seed}
        last=-1
        while last<len(T):
            last=len(T)
            for key in S:
                if all(i in T for i,t in R[key].items() if t<0):
                    T.update(R[key])
        if len(T)==len(v): return seed
    return None

def facet_point(m,key):
    # integer slopes, one exceptional row; all other inequalities strict
    slopes=[None]+[2*j for j in range(1,m)]
    if key==('first',): slopes[1]=0
    if key[0]=='convex':
        j=key[1]//2
        slopes[j]=slopes[j-1]
    base=2*m*slopes[-1]-2*sum(slopes[1:])+(0 if key==('end',) else 10*m)
    y={2:base}
    for j in range(1,m): y[2*j+2]=y[2*j]+2*slopes[j]
    for n in range(3,2*m,2): y[n]=n
    if key==('zero',): y[3]=0
    if key[0]=='inc': y[key[1]+2]=y[key[1]]
    if key[0]=='mid':
        n=key[1]
        y[n]=(y[n-1]+y[n+1])//2
        for k in range(n+2,2*m,2): y[k]=(y[k-1]+y[k+1])//2-1
    if key[0]=='mix':
        n,e=key[1:]; a=e-1
        for k in (n,n+2): y[k]=y[e]+a*(k-e)
        for k in range(n+4,2*m,2): y[k]=(y[k-1]+y[k+1])//2-1
    return y

def reconstruct(m,y):
    # An independent all-lines search: intersect every pair of
    # equality constraints (including a=0 or b=0), then take maxima.
    z={k:0 for k in y}
    for c in range(3,2*m+2,2):
        J=[k for k in y if k%2==0 or k>=c]
        candidates={(Q(0),min(y[k] for k in J)),(min(Q(y[k],k) for k in J),Q(0))}
        for j,k in combinations(J,2):
            a=Q(y[k]-y[j],k-j); b=y[k]-k*a
            if min(a,b)>=0: candidates.add((a,b))
        for a,b in candidates:
            if any(a*k+b>y[k] for k in J): continue
            for k in J: z[k]=max(z[k],a*k+b)
    assert z==y,(m,y,z)

def vertex(A,n):
    # Null vector of an (n-1) by n active matrix by integer elimination
    # and exact back-substitution; skip non-maximal rank or mixed signs.
    piv=[]; f=None
    for j in range(n):
        k=len(piv)
        u=next((i for i in range(k,n-1) if A[i][j]),None)
        if u is None:
            if f is not None: return None
            f=j; continue
        piv.append(j); A[k],A[u]=A[u],A[k]
        for i in range(k+1,n-1):
            if not A[i][j]: continue
            g=gcd(A[k][j],A[i][j])
            a,b=A[k][j]//g,A[i][j]//g
            A[i]=[a*x-b*y for x,y in zip(A[i],A[k])]
    assert len(piv)==n-1
    v=[0]*n;v[f]=1
    for j,row in reversed(list(zip(piv,A))):
        u=-sum(a*b for a,b in zip(v,row))
        if u*row[j]<0:return None
        if not u:continue
        g=gcd(u,row[j]);v=[abs(row[j]//g)*x for x in v];v[j]=abs(u//g)
    return tuple(v)

def census(m,R,E):
    d=2*m-1
    W=[tuple(r.get(j,0) for j in range(2,2*m+1)) for r in R.values()]
    V=set()
    for A in combinations(W,d-1):
        v=vertex(list(A),d)
        if v and all(sum(x*y for x,y in zip(r,v))>=0 for r in W):
            V.add(v)
    D=set()
    for v in V:
        y=dict(enumerate(v,2))
        reconstruct(m,y)
        if unique_max_witness(R,y) is not None:D.add(v)
    assert D==E,(m,D,E)
    return len(V),len(D)

def graph_test(n,m):
    R=rows(m)
    edges=list(combinations(range(n),2))
    active_count=0
    for mask in range(1<<len(edges)):
        adj=[[] for _ in range(n)]
        for t,(i,j) in enumerate(edges):
            if mask>>t&1:adj[i].append(j);adj[j].append(i)
        if not any(k in adj[i] for i in range(n) for j in adj[i] for k in adj[j]):continue
        active_count+=1
        p={j:0 for j in range(2,2*m+1)}
        for i in range(n):
            col=[int(j in adj[i]) for j in range(n)]
            for j in p:
                col=[sum(col[u] for u in nbr) for nbr in adj]
                p[j]+=col[i]
        for key,row in R.items():
            lhs=prod(p[i]**t for i,t in row.items() if t>0)
            rhs=prod(p[i]**(-t) for i,t in row.items() if t<0)
            assert lhs>=rhs,(n,mask,key,p)
    return active_count

if __name__=='__main__':
    count=0
    for m in range(1,19):
        R=rows(m)
        if m==1:
            assert len(R)==1; assert active(R,{2:1})==set()
            continue
        assert len(R)==(m*m+3*m-2)//2
        assert active(R,facet_point(m,('none',)))==set()
        for key in R:
            y=facet_point(m,key)
            assert active(R,y)=={key},(m,key,active(R,y))
            count+=1
        E=set()
        for c in range(3,2*m+2,2):
            for a,b in ((1,0),(0,1)):
                v=ray(m,c,a,b)
                assert unique_max_witness(R,v) is not None
                g=gcd(*v.values())
                E.add(tuple(x//g for x in v.values()))
        assert len(E)==2*m
        if m<=5:print('m,facets,ordinary,doubly',m,len(R),*census(m,R,E))
    print('facet witnesses m=2..18',count)
    print('positive profiles by n=1..6, m=6',[graph_test(n,6) for n in range(1,7)])

