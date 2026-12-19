"""Tanwei #409: stdlib exact replay; no LP solver, random seed or input files."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod


def es(u, v):
    return tuple(sorted((u, v)))


def homs(n, source_edges, m, host_edges=None):
    """Yield every labeled hom; host_edges=None means K_m."""
    a = [set() for _ in range(m)]
    if host_edges is None:
        for u in range(m):
            a[u] = set(range(m)) - {u}
    else:
        for u, v in host_edges:
            a[u].add(v)
            a[v].add(u)
    early = [[] for _ in range(n)]
    for u, v in source_edges:
        early[max(u, v)].append(min(u, v))
    p = []
    def go():
        k = len(p)
        if k == n:
            yield tuple(p)
            return
        for v in range(m):
            if all(p[j] in a[v] for j in early[k]):
                p.append(v)
                yield from go()
                p.pop()
    yield from go()


A, B = (0, 2, 4), (1, 3, 5)
core = tuple(es(u, v) for u, v in product(A, B))
S_CLIQUES = ((0, 6, 7), (1, 8, 9))
T_CLIQUES = ((0, 4, 5), (3, 6, 7))
S = core + tuple(e for c in S_CLIQUES for e in combinations(c, 2))
T = ((0, 1),(1, 2),(2, 3),(0, 8),(0, 9),(0, 10)) + tuple(
    e for c in T_CLIQUES for e in combinations(c, 2))
A_TRI = set(sum(S_CLIQUES, ()))
LEAF = A_TRI - {0, 1}


def core_weight(u, v):
    return "x" if {u, v} == {0, 1} else (
        "y" if any(w in (0, 1) for w in (u, v)) else "z")


def price(p):
    """Symmetric total price written as an exact symbolic linear form."""
    p_e = [es(p[i], p[j]) for i, j in T]
    out = Counter("a" if v in (0, 1) else ("c" if v in LEAF else "b") for v in p)
    for (i, j), (u, v) in zip(T, p_e):
        if any({i, j} <= set(C) for C in T_CLIQUES):
            continue
        out[core_weight(u, v) if (u, v) in core else (
            "r" if any(w in (0, 1) for w in (u, v)) else "s")] += 1
    out["u"] = len(T_CLIQUES)
    return out


def check_tree(E):
    assert len(E) == 5 and all(e in core for e in E)
    reach = {0}
    while any(len(set(e) & reach) == 1 for e in E):
        for e in E:
            if set(e) & reach:
                reach.update(e)
    assert reach == set(range(6))
    return Counter(core_weight(*e) for e in E)


def eval_form(form, at):
    return sum(at.get(k, 0) * v for k, v in form.items())


def sum_forms(data):
    out = Counter()
    for w, row in data:
        for k, v in row.items():
            out[k] += w*v
    return {k:v for k,v in out.items() if v}


def run_lp_certificates():
    ps = set(homs(11, T, 10, S))
    assert len(ps) == 30792
    begin = (0, 3, 2, 1, 6, 7, 8, 9)
    base = Counter(a=2, b=2, c=4, y=2, z=1, u=2)
    fm = [price(begin+(x,)*3) for x in (1, 3, 6)]
    leaf_forms = [dict(a=1,x=1),dict(b=1,y=1),dict(c=1,r=1)]
    for k,x in enumerate((1,3,6)):
        assert begin+(x,)*3 in ps
        assert fm[k] == sum_forms([(1,base),(3,leaf_forms[k])])

    j0=((0,3),(0,5),(1,2),(1,4),(2,3))
    j1=((0,1),(0,3),(0,5),(1,4),(2,3))
    j2=((0,1),(0,3),(0,5),(1,2),(1,4))
    trees=list(map(check_tree,(j0,j1,j2)))
    assert sum_forms(zip((8,1,1),trees)) == dict(x=2,y=39,z=9)
    b_vertex=dict(a=2,b=4,c=4,u=2)
    true_normalized_upper=sum_forms([(9,base),*zip((2,21,4),leaf_forms)])
    fake_normalized_upper=sum_forms([(10,base),*zip((2,24,4),leaf_forms)])
    assert sum_forms([(10,b_vertex),*zip((8,1,1),trees),
                      (-1,true_normalized_upper)]) == dict(b=1,u=2,r=-4)
    assert sum_forms([(11,b_vertex),(11,dict(x=1,y=4,z=4)),
                      (-1,fake_normalized_upper)]) == dict(x=9,z=34,u=2,r=-4)
    true_primal=dict(x=1,y=1,z=1,r=1,s=1,u=2)
    fake_primal=dict(a=1,c=1,y=1)
    assert {eval_form(price(p),true_primal) for p in ps} == {10}
    assert min(eval_form(price(p),fake_primal) for p in ps) == 11
    assert eval_form(b_vertex,true_primal) + 5 == 9
    assert eval_form(b_vertex,fake_primal) + 4 == 10
    parts=((0,1),(2,3),(4,),(5,))
    assert all(any(es(u,v) in core for u in parts[i] for v in parts[j])
               for i,j in combinations(range(4),2))
    print("exact LP slopes 10/9 versus false full-edge 11/10; 30,792 maps; K4 minor verified")


def clique_counts(q):
    s=sum(mult*prod(range(q-j+1,q+1))*(q-j)**3
          for j,mult in enumerate((1,3,1),1))*((q-1)*(q-2))**2
    t=q*(q-1)**8*(q-2)**2
    return s,t


def run_host():
    for q in (3,4,5):
        assert clique_counts(q) == (sum(1 for _ in homs(10,S,q)),
                                   sum(1 for _ in homs(11,T,q)))
    s,t=clique_counts(42)
    s,t=3*s,3*t
    assert (s,t)==(35659346720457600,1609760926190793600)
    assert t**10 < s**11
    print("ordinary sharp obstruction at n=126:",s,t)


def xy_projection(M, R):
    # all three classes each indexed by Z/M; A--B and B--C difference r, A--C difference 2r
    p=tuple({(x,(x+d*r)%M) for x in range(M) for r in R} for d in (1,1,2))
    triples=[(x,y,z) for x,y,z in product(range(M),repeat=3)
             if (x,y) in p[0] and (y,z) in p[1] and (x,z) in p[2]]
    expected={(x,(x+r)%M,(x+2*r)%M) for x in range(M) for r in R}
    assert len(triples)==M*len(R) and set(triples)==expected
    for i,j in combinations(range(3),2):
        assert len({(x[i],x[j]) for x in triples})==len(triples)
    return set((x,y) for x,y,_ in triples)


def run_gadgets():
    for M, R in [(5,(0,1)),(11,(0,1,3)),(37,(0,1,3,4)),(1,(0,))]:
        xy_projection(M,R)
    P=xy_projection(5,(0,1)); R=xy_projection(5,(0,2))
    perms=list(permutations(range(5)))
    tot=sum(sum((p[a],q[b]) in R for a,b in P) for p,q in product(perms,repeat=2))
    assert len(perms)**2 == 14400
    assert tot*25 == len(P)*len(R)*len(perms)**2
    print("exact RS projections, 14,400 two-clique gluings; mean 4")


if __name__ == "__main__":
    run_lp_certificates()
    run_host()
    run_gadgets()
