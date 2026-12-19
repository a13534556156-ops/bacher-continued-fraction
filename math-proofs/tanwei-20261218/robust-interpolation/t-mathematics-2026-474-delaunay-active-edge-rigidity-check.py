#!/usr/bin/env python3
"""#474 exact Delaunay faces, direction covers, and interpolation witnesses."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def at(x,v,t):
    return tuple(a+t*b for a,b in zip(x,v))


def average(P,w=None):
    if w is None:
        w = [1]*len(P)
    return tuple(F(sum(c*x for c,x in zip(w,col)),sum(w)) for col in zip(*P))


def det(A):
    if not A:
        return 1
    return sum((-1)**j * v * det([r[:j]+r[j+1:] for r in A[1:]])
               for j,v in enumerate(A[0]))


def sym_psd(Q):
    d = len(Q)
    return all(det([[Q[i][j] for j in I] for i in I]) >= 0
               for k in range(1,d+1) for I in combinations(range(d),k))


def solve(A,b):
    T = [[F(x) for x in r]+[F(y)] for r,y in zip(A,b)]
    for i in range(len(T)):
        z = next((r for r in range(i,len(T)) if T[r][i]), None)
        if z is None:
            return None
        T[i],T[z] = T[z],T[i]
        r = [v/T[i][i] for v in T[i]]
        T[i] = r
        for j,s in enumerate(T):
            u = s[i]
            if j!=i and u:
                T[j] = [v-u*x for v,x in zip(s,r)]
    return tuple(r[-1] for r in T)


def q(C,x):
    return sum(F(c,2)*u*u for c,u in zip(C,x))


def plane(a,v):
    return dot(a,v+(1,))


def lower_cells(S,C):
    """Return maximal contact cells, with affine lifted supporting planes."""
    d = len(C)
    z = {v:q(C,v) for v in S}
    out = {}
    for J in combinations(S,d+1):
        a = solve([v+(1,) for v in J],[z[v] for v in J])
        if a is None:
            continue
        slack = {v:z[v]-plane(a,v) for v in S}
        if min(slack.values()) >= 0:
            out[tuple(v for v in S if not slack[v])] = a
    assert out and set().union(*map(set,out))==set(S)
    return out


def facets(V):
    d = len(V[0])
    out = {}
    for P in combinations(V,d):
        A = [v+(1,) for v in P]
        a = tuple((-1)**j*det([r[:j]+r[j+1:] for r in A]) for j in range(d+1))
        if not any(a):
            continue
        vals = [plane(a,v) for v in V]
        if min(vals) == max(vals) == 0:
            continue
        if min(vals) >= 0:
            vals,a = [-v for v in vals],tuple(-x for x in a)
        if max(vals)<=0:
            a = tuple(F(x,abs(next(v for v in a if v))) for x in a)
            out[a] = frozenset(v for v,t in zip(V,vals) if not t)
    return out


def edges(V,Fac):
    out = []
    for u,v in combinations(V,2):
        face = set(V)
        for P in Fac.values():
            if u in P and v in P:
                face.intersection_update(P)
        if face=={u,v}:
            out.append((u,v))
    return out


def direction(u):
    return tuple(F(x,next(v for v in u if v)) for x in u)


def split(V,Fac,E,x,valid):
    """Construct supported weights by finite splits in directions in valid."""
    work = [(x,F(1),0)]
    out = {}
    leaves = 0
    d = len(x)
    while work:
        p,w,k = work.pop()
        assert k <= d
        if p in V:
            leaves += 1
            out[p] = out.get(p,0)+w
            continue
        slacks = {a:-plane(a,p) for a in Fac}
        assert min(slacks.values()) >= 0
        face = set(V)
        for a in Fac:
            if not slacks[a]:
                face.intersection_update(Fac[a])
        r,s = next((u,v) for u,v in E if u in face and v in face)
        v = sub(s,r)
        assert direction(v) in valid
        lo = max(F(t,dot(a,v)) for a,t in slacks.items() if dot(a,v)<0)
        hi = min(F(t,dot(a,v)) for a,t in slacks.items() if dot(a,v)>0)
        assert lo<0<hi
        lam = F(hi,hi-lo)
        work += [(at(p,v,lo),w*lam,k+1),(at(p,v,hi),w*(1-lam),k+1)]
    assert leaves<=2**d and sum(out.values())==1
    assert tuple(sum(w*p[i] for p,w in out.items()) for i in range(d))==x
    return out


def upper_slack(u):
    r = dot(u,u)
    return [[int(i==j)-F(a*b,r) for j,b in enumerate(u)] for i,a in enumerate(u)]


def quantitative_edge(S,C,V,a,Fac,edge):
    """Axis menus H_i=C+I-e_i e_i^T; verify a rational gap certificate."""
    u,v = edge
    e = sub(u,v)
    assert sum(x!=0 for x in e)>1
    x = average([u,v])
    d = len(C)
    active = [k for k,P in Fac.items() if u in P and v in P]
    b = tuple(sum(k[j] for k in active) for j in range(d+1))
    assert all(plane(b,p)<0 for p in V if p not in edge)
    tau = min([F(1)]+[
        F(q(C,p)-plane(a,p), 2*plane(b,p)) for p in S if plane(b,p)>0])
    ell = at(a,b,tau)
    slacks = {p:q(C,p)-plane(ell,p) for p in S}
    assert slacks[u]==slacks[v]==0
    delta = min(k for p,k in slacks.items() if p not in edge)
    assert delta>0
    gamma = max(F(t*t,dot(e,e)) for t in e)
    R = [[F(e[i]*e[j],dot(e,e))-gamma*int(i==j) for j in range(d)] for i in range(d)]
    def valR(z):
        return F(dot(z,[dot(r,z) for r in R]),2)
    P = valR(sub(u,x))
    assert P > 0 and P==valR(sub(v,x))
    D = max(abs(valR(sub(p,x))) for p in S)
    B = plane(ell,x)-q(C,x)
    assert B>0
    al = min(C)
    eps = min(F(1,16), F(al,16), F(P*al,8*B))
    rho = F(4*eps*eps,al)
    assert eps<=F(1,4) and rho<=F(1,2) and rho*B<=eps*P/2
    Q = [[(1-rho)*C[i]*int(i==j)+eps*R[i][j] for j in range(d)] for i in range(d)]
    for k in range(d):
        for sign in (-1,1):
            Hpm = [[(C[i]+int(i!=k))*int(i==j)+sign*Q[i][j]
                    for j in range(d)] for i in range(d)]
            assert sym_psd(Hpm)
    gap = delta*(eps*P-rho*B)/(delta+eps*(P+D))
    assert gap>0
    return gap


def main():
    rng = Random(474)
    counts = [0,0,0,0]
    rngdata = []
    for d in (2,3):
        coords = tuple(product(range(4),repeat=d))
        corner = ((0,)*d,)+tuple(tuple(int(i==j)*3 for i in range(d)) for j in range(d))
        for t in range(12):
            S = tuple(sorted(set(corner+tuple(rng.sample(coords,4)))))
            C = tuple(rng.randint(1,5) for i in range(d))
            rngdata.append((S,C))
        rngdata.append((tuple(product(range(2),repeat=d)),(1,)*d))
        rngdata.append((tuple(product(range(2),repeat=d)) + ((F(1,2),)*d,), (1,)*d))
    for S,C in rngdata:
        dc = lower_cells(S,C)
        all_dirs = set()
        prepared = {}
        for V,a in dc.items():
            Fac = facets(V)
            E = edges(V,Fac)
            prepared[V] = (Fac,E)
            counts[0] += 1
            for u,v in E:
                ray = direction(sub(u,v))
                all_dirs.add(ray)
        for e in all_dirs:
            H = upper_slack(e)
            assert sym_psd(H) and all(dot(r,e)==0 for r in H)
            # Among observed edge directions the kernel hits only the intended line.
            assert {u for u in all_dirs if all(dot(r,u)==0 for r in H)}=={e}
            counts[1] += 1
        for V,a in dc.items():
            Fac,E = prepared[V]
            for _ in range(4):
                weights = [rng.randint(0,9) for v in V]
                if not any(weights):
                    weights[0]=1
                x = average(V,weights)
                mu = split(V,Fac,E,x,all_dirs)
                assert sum(c*q(C,p) for p,c in mu.items()) == plane(a,x)
                counts[2] += 1
            for e in E:
                if sum(x!=0 for x in sub(*e))>1:
                    quantitative_edge(S,C,V,a,Fac,e)
                    counts[3] += 1

    # All 32 subconfigurations of a 3x3 grid with the four box corners retained.
    all9 = set(product(range(3),repeat=2))
    corners = set(product((0,2),repeat=2))
    opt = sorted(all9-corners)
    n_tensor = 0
    for mask in range(32):
        S = tuple(sorted(corners | {v for k,v in enumerate(opt) if mask&(1<<k)}))
        dc = lower_cells(S,(1,1))
        covered = all(sum(t!=0 for t in sub(u,v))==1
                      for V in dc for u,v in edges(V,facets(V)))
        is_tensor = len(S)==len({v[0] for v in S})*len({v[1] for v in S})
        assert covered == is_tensor
        n_tensor += covered
    assert n_tensor==4

    # A skew basis may give a tensor in its own coordinates, yet the
    # metric lower subdivision has an extra edge when the basis is not orthogonal.
    skew = ((0,0),(1,0),(1,1),(2,1))
    skew_dirs = {direction((1,0)), direction((1,1))}
    skdc = lower_cells(skew,(1,1))
    skew_missing = {direction(sub(u,v)) for V in skdc for u,v in edges(V,facets(V))}-skew_dirs
    assert len(skdc)==2 and skew_missing == {direction((0,1))}

    S = ((0,0),(1,0),(0,1))
    C = (1,1)
    [(V,a)] = lower_cells(S,C).items()
    g = quantitative_edge(S,C,V,a,facets(V),((1,0),(0,1)))
    assert g == F(1,260)  # algorithmic certified gap, not the exact sqrt(2)/4 value
    p = (F(3,2),F(1,2))
    S = tuple(product(range(3),range(2)))+((F(1,2),F(1,2)),)
    dc = lower_cells(S,(1,1))
    assert max(plane(a,p) for a in dc.values())-q((1,1),p)==F(1,4)
    assert len(S)==7 and 3*3!=len(S)
    print('exact lower cells, distinct per-input direction kernels, recursive interpolants, uncovered-edge certificates:',
          *counts)
    print('box subconfigurations: 32; tensor/every-edge-covered:',n_tensor, '; skew basis: diagonal uncovered')
    print('triangle rational gap certificate:',g,'; surplus-point global lower remains',F(1,4))
    print('author replay: PASS')


if __name__=='__main__':
    main()
