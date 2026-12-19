#!/usr/bin/env python3
"""Dual-cluster modal flow: exact rational exponent arithmetic, no library.
Read JSON from stdin. The output is generic; special coefficients can cancel.
Orders are nonnegative rational integers or strings such as "3/2".
"""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
import json
import sys

def clusters(I,T,hp=0):
    """(interval of leaves, increment, children), where leaves have increment zero."""
    if len(I)==1:
        return I,0,()
    h=min(T[i,j][0] for i,j in combinations(I,2))
    groups=[]
    for i in I:
        for g in groups:
            if T[g[0],i][0]>h:
                g.append(i)
                break
        else:
            groups.append([i])
    return I,h-hp,tuple(clusters(tuple(g),T,h) for g in groups)


def pc(I,T):
    return sum(T[x][0] for x in combinations(I,2))


class MinFlow:
    def __init__(self):
        self.G=defaultdict(list)

    def edge(self,a,b,c):
        e=[b,c,1,None]
        r=[a,-c,0,e]
        e[-1]=r
        self.G[a].append(e)
        self.G[b].append(r)
        return e

    def marginal(self,a,b,c,cap):
        for j in range(cap):
            self.edge(a,b,c*j)

    def augment(self,start,end):
        dist={start:0}
        for _ in range(len(self.G)-1):
            change=False
            for a,adj in self.G.items():
                if a not in dist:
                    continue
                for b,c,k,r in adj:
                    if k and (b not in dist or dist[a]+c<dist[b]):
                        dist[b]=dist[a]+c
                        change=True
            if not change:
                break
        if end not in dist:
            return None
        # Find a simple shortest path in the tight-edge graph.
        stack=deque([start])
        via={start:None}
        while stack and end not in via:
            a=stack.popleft()
            for e in self.G[a]:
                b,c,k,_=e
                if k and b in dist and dist[a]+c==dist[b] and b not in via:
                    via[b]=(a,e)
                    stack.append(b)
        assert end in via
        b=end
        while b!=start:
            a,e=via[b]
            e[2]-=1
            e[-1][2]+=1
            b=a
        return dist[end]


def flow_cost(b,d,V,U):
    n,m=len(b[0]),len(b)
    I=tuple(range(n))
    mode=clusters(I,V)
    G=MinFlow()
    start,end='source','sink'
    srefs=[G.edge(start,('x',i),0) for i in I]
    trefs=[]
    for h in range(m):
        if not d[h]:
            continue
        rr=tuple(range(len(d[h])))
        tm=clusters(rr,U[h])
        for i in I:
            if b[h][i] is not None:
                G.edge(('x',i),('m',h,(i,)),b[h][i])
        node=('join',h)
        def up(tr,parent):
            ids,inc,ch=tr
            cur=('m',h,ids)
            G.marginal(cur,parent,inc,min(len(ids),len(rr)))
            for c in ch:
                up(c,cur)
        up(mode,node)
        def down(tr,parent):
            ids,inc,ch=tr
            cur=('t',h,ids)
            G.marginal(parent,cur,inc,min(len(ids),n))
            for c in ch:
                down(c,cur)
            if not ch:
                trefs.append(G.edge(cur,end,d[h][ids[0]]))
        down(tm,node)
    out=[0]
    prev_s,prev_t=set(),set()
    while True:
        a=G.augment(start,end)
        if a is None:
            return out
        out.append(out[-1]+a)
        cur_s={i for i,e in enumerate(srefs) if not e[2]}
        cur_t={i for i,e in enumerate(trefs) if not e[2]}
        assert prev_s<=cur_s and prev_t<=cur_t and len(cur_s)==len(cur_t)==len(out)-1
        if len(out)>=3:
            assert a>=out[-2]-out[-3]
        prev_s,prev_t=cur_s,cur_t



def checked_orders(matrix, size):
    """Validate a symmetric nonnegative order array with ultrametric inequalities."""
    if len(matrix)!=size or any(len(r)!=size for r in matrix):
        raise ValueError("order-array dimension mismatch")
    A=[[F(v) for v in r] for r in matrix]
    if any(A[i][i]!=0 for i in range(size)):
        raise ValueError("order diagonal must be zero (a placeholder)")
    for i,j in combinations(range(size),2):
        if A[i][j] != A[j][i] or A[i][j]<0:
            raise ValueError("orders must be symmetric and nonnegative")
        if any(A[i][j]<min(A[i][l],A[l][j]) for l in range(size) if l!=i and l!=j):
            raise ValueError("orders must satisfy v_ij >= min(v_il,v_lj)")
    return {(i,j):(A[i][j],1) for i,j in combinations(range(size),2)}


def generic_costs(mode_orders, clock_orders, gain_orders, row_orders):
    """Exact assignment costs and corresponding generic Gram powers.
    gain_orders[h][i] null means mode i structurally invisible to probe h.
    clock_orders[h] is within-probe time-pair orders; row_orders are orders of row multipliers.
    """
    n=len(mode_orders)
    m=len(gain_orders)
    if not n or not m or len(clock_orders)!=m or len(row_orders)!=m:
        raise ValueError("at least one mode and one probe; matching probe lists required")
    if any(len(r)!=n for r in gain_orders):
        raise ValueError("gain-order rows must match the mode count")
    b=[[None if v is None else F(v) for v in row] for row in gain_orders]
    d=[[F(v) for v in row] for row in row_orders]
    if any(x is not None and x<0 for row in b for x in row) or any(x<0 for row in d for x in row):
        raise ValueError("gain and row orders must be nonnegative")
    V=checked_orders(mode_orders,n)
    U=[checked_orders(C,len(r)) for C,r in zip(clock_orders,d)]
    p=flow_cost(b,d,V,U)
    return {"generic_rank":len(p)-1,"minor_powers":[str(v) for v in p],
            "positive_gram_eigenvalue_powers":[str(2*(y-x)) for x,y in zip(p,p[1:])]}


def main():
    req=json.load(sys.stdin)
    print(json.dumps(generic_costs(req["mode_orders"],req["clock_orders"],
                                   req["gain_orders"],req["row_orders"]),indent=2))


if __name__=="__main__":
    main()
