#!/usr/bin/env python3
"""TV #442. Exact rational sharpness checks and the majority-box extractor."""
from fractions import Fraction as Q
from itertools import product
from functools import reduce
from operator import mul
from random import Random
def prod(xs): return reduce(mul,xs,Q(1))

def setup(mu):
    v=list(product(*(range(len(a)) for a in mu)))
    m={x:prod(mu[i][j] for i,j in enumerate(x)) for x in v}
    return set(v),m

def obj(mu,w,A):
    _,m=setup(mu)
    total=Q(0)
    for i,wi in enumerate(w):
        fibers={}
        for v,u in m.items():
            k=v[:i]+v[i+1:]
            a,b=fibers.get(k,(Q(0),Q(0)))
            fibers[k]=(a+u,b+u*(v in A))
        total+=wi*sum(min(b,a-b) for a,b in fibers.values())
    return total

def extract(mu,w,A):
    """Box for a majority-oriented near minimizer, no adjustment of atomic masses."""
    n=len(mu)
    if n==1:return A
    i=max(range(n),key=lambda i:w[i])
    rest=mu[:i]+mu[i+1:]
    wr=w[:i]+w[i+1:]
    vs,m=setup(rest)
    def put(r,j):return r[:i]+(j,)+r[i:]
    def slice_mass(j):
        return sum(m[r] for r in vs if put(r,j) in A)
    def fiber(r):
        return sum(mu[i][j] for j in range(len(mu[i])) if put(r,j) in A)
    p=sum(mu[i][j]*slice_mass(j) for j in range(len(mu[i])))
    tie=False
    if p==Q(1,2):
        h=sum(m[r] for r in vs if fiber(r)>Q(1,2))
        if h<p:
            A=set(put(r,j) for r in vs for j in range(len(mu[i])))-A
            tie=True
    M=sum(m[r] for r in vs if fiber(r)>Q(1,2) or (tie and fiber(r)==Q(1,2)))
    S={j for j in range(len(mu[i])) if 2*slice_mass(j)>=M}
    gam=sum(mu[i][j] for j in S)
    B={r for r in vs if 2*sum(mu[i][j] for j in S if put(r,j) in A)>=gam}
    returned=extract(rest,wr,B)
    return {put(r,j) for r in returned for j in S}

def allboxes(mu):
    choices=[list(range(1<<len(x))) for x in mu]
    V,_=setup(mu)
    for S in product(*choices):
        yield {x for x in V if all((s>>j)&1 for s,j in zip(S,x))}

q=Q(3,4); p=q*q
for k in range(3,25):
    t=Q(1,2**k)
    q1=q+t; q2=p/q1
    mu=((q,q1-q,1-q1),(q2,q-q2,1-q))
    A={(0,0),(1,0)}
    deficit=obj(mu,(1,1),A)-(2*q-2*p)
    assert deficit==t*t/(q+t)
    V,M=setup(mu)
    def vols(B):return [sum(mu[i][j] for j in {x[i] for x in B}) for i in range(2)]
    nearest=min(sum(M[x] for x in A^B) for B in allboxes(mu) if vols(B)==[q,q])
    assert nearest==2*p*t/(q+t)
    s=t/2
    mm=((q-s,s,s,1-q-s),(1-q,2*q-1,1-q))
    E={(0,0),(0,1),(2,1),(2,2)}
    Dlt=obj(mm,(1,1),E)-(2*q-2*p)
    assert Dlt==s/2
    V,M=setup(mm)
    assert min(sum(M[x] for x in E^B) for B in allboxes(mm))==Dlt
    Qb=extract(mm,(1,1),E)
    assert sum(M[x] for x in E^Qb)==Dlt

rng=Random(442); rat=[]; ncheck=0
for dim in (2,3,4):
    for jj in range(30):
        q=tuple(Q(rng.randint(86,96),100) for _ in range(dim))
        t=Q(1,2**rng.randint(12,20))
        mu=tuple((v-t,t,1-v-t,t) for v in q)
        V,M=setup(mu)
        opt={v for v in V if all(j<2 for j in v)}
        A=set(opt)
        cand=[x for x in sorted(opt) if 1 in x]
        rng.shuffle(cand)
        for x in cand[:1+jj%4]:
            i=x.index(1)
            y=x[:i]+(3,)+x[i+1:]
            if y not in A and x in A:
                A.remove(x); A.add(y)
        assert sum(M[x] for x in A)==prod(q)
        delta=obj(mu,q,A)-obj(mu,q,opt)
        B=extract(mu,q,A)
        dist=sum(M[x] for x in A^B)
        assert delta>=0
        if delta:rat.append(dist/delta)
        else:assert not dist
        ncheck+=1
print("22 exact quadratic mass perturbations; 22 exact linear structural perturbations")
print(f"{ncheck} rational planted events; reconstruction loss / deficit max {max(rat)} = {float(max(rat)):.6f}")
