#!/usr/bin/env python3
"""Generate a compact #435 graph-lift certificate, or stream an explicit edge list.

python3 lift.py instance.json
python3 lift.py instance.json --edges --max-explicit-edges 1000000
instance.json: {"masses":["1","2"], "edges":[[0,1,"1"]]}
Rational weights: strings in Fraction syntax, or integers. Vertices start at 0.
"""
import argparse
import json
from fractions import Fraction
from math import lcm, ceil

def lifting_certificate(masses, edges):
    m=[Fraction(a) for a in masses]
    n=len(m)
    if n<2 or min(m)<=0:
        raise ValueError("at least two vertices, each with positive rational mass")
    costs={}
    for i,j,x in edges:
        x=Fraction(x)
        if not isinstance(i,int) or not isinstance(j,int) or not (0<=i<n and 0<=j<n and i!=j and x>0):
            raise ValueError("edge endpoints must be distinct indices and edge weights must be positive")
        uv=tuple(sorted((i,j)))
        if uv in costs: raise ValueError("combine parallel edges into a single weight first")
        costs[uv]=x
    reached={0}
    while True:
        prev=len(reached)
        for i,j in costs:
            if i in reached or j in reached:reached.update([i,j])
        if len(reached)==prev:break
    if len(reached)!=n:raise ValueError("the weighted graph must be connected")
    Q=lcm(*(v.denominator for v in m+list(costs.values())))
    mu=[int(v*Q) for v in m]
    bs={uv:int(x*Q) for uv,x in costs.items()}
    used=[0]*n
    for (i,j),b in bs.items():used[i]+=b;used[j]+=b
    r=1
    while 8*r*max(mu)>(1<<r)*min(mu):r+=1
    L=1<<r
    s=max(2,r)
    B=max(2*Fraction(u,v) for u,v in zip(used,mu))
    K=max(ceil(Fraction(2*max(used),min(mu))),
          ceil(Fraction(8*r,min(mu))), (4*B*L*s*s).__floor__()+1)
    degree=[K*x for x in mu]
    t=2*((max(degree)+2*L)//(2*L))
    N=L*t
    k=[d-u for d,u in zip(degree,used)]
    assert all(r*t<=v<N for v in k)
    assert max(degree)<N
    alpha=Fraction(t,2*s*s*max(degree))
    assert B/K<alpha/2
    return dict(denominator=Q,speed_scale=K,number_fibers=n,fiber_size=N,
                hypercube_dimension=r,clusters_per_fiber=L,clone_count=t,
                total_degree_by_fiber=degree,inner_degree_by_fiber=k,
                between_fiber_degrees=[[i,j,b] for (i,j),b in sorted(bs.items())],
                no_transverse_modes_below=str(alpha/2),
                number_vertices=n*N,number_edges=N*sum(degree)//2)

def explicit_edges(c):
    N=c["fiber_size"];t=c["clone_count"];L=c["clusters_per_fiber"]
    ell=c["hypercube_dimension"]
    directions=[1<<j for j in range(ell)]
    directions += [x for x in range(1,L) if x not in directions]
    for i,k in enumerate(c["inner_degree_by_fiber"]):
        base=i*N;idx=0
        for delta in directions:
            for q in range(t):
                if idx>=k:break
                for g in range(L):
                    j=g^delta
                    if g<j:
                        for a in range(t):
                            yield base+g*t+a,base+j*t+(a+q)%t
                idx+=1
            if idx>=k:break
        for s in range(k-idx):
            for g in range(L):
                off=base+g*t
                yield off+s,off+t-1
                for a in range(1,t//2):
                    yield off+(s+a)%(t-1),off+(s-a)%(t-1)
    for i,j,b in c["between_fiber_degrees"]:
        for shift in range(b):
            for u in range(N):yield i*N+u,j*N+(u+shift)%N

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("instance")
    ap.add_argument("--edges",action="store_true",help="stream original undirected edges, one 0-indexed pair per line")
    ap.add_argument("--max-explicit-edges",type=int,default=1000000)
    a=ap.parse_args()
    with open(a.instance,encoding="utf-8") as f:
        raw=json.load(f,parse_float=str)
    c=lifting_certificate(raw["masses"],raw["edges"])
    if not a.edges:
        print(json.dumps(c,ensure_ascii=False,indent=2))
    elif c["number_edges"]>a.max_explicit_edges:
        ap.error(f"edge count {c['number_edges']} exceeds cap; default certificate is compact")
    else:
        for i,j in explicit_edges(c):print(i,j)
if __name__=="__main__":
    main()
