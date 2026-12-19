#!/usr/bin/env python3
"""Exact coordinate Jensen certificate on a rational rectangular grid.
Read JSON from stdin (or call certificate). Numeric strings such as "1/3"
or integers are recommended. See Tanwei #473 for the curvature connection.
"""
from fractions import Fraction as F
from itertools import product
import json
import sys

def grid(points):
    axes = [sorted(set(map(F, a))) for a in zip(*points)]
    pts = list(product(*axes))
    pos = {p: i for i, p in enumerate(pts)}
    spl = []
    ranges = [range(len(a)) for a in axes]
    for inds in product(*ranges):
        p = tuple(a[j] for a, j in zip(axes, inds))
        for k, j in enumerate(inds):
            a = axes[k]
            if 0 < j < len(a)-1:
                lo, hi = a[j-1], a[j+1]
                q = p[:k]+(lo,)+p[k+1:]
                r = p[:k]+(hi,)+p[k+1:]
                al = (hi-p[k])/(hi-lo)
                spl.append((pos[p], pos[q], pos[r], al))
    return pts, pos, spl


def phase1(pts, pos, spl, x, mu):
    """Return 'split' with nonnegative occupations, or 'separate' with a nodal witness."""
    n, m = len(pts), len(spl)
    assert sum(mu.values()) == 1 and all(v >= 0 for v in mu.values())
    b = [(F(1) if p == x else F(0))-mu.get(p, F(0)) for p in pts]
    sig = [-1 if v < 0 else 1 for v in b]
    T = [[F(0)]*(m+n)+[abs(v)] for v in b]
    for i, row in enumerate(T):
        row[m+i] = F(1)
    for k, (i,j,l,a) in enumerate(spl):
        T[i][k], T[j][k], T[l][k] = F(sig[i]), -sig[j]*a, -sig[l]*(1-a)
    bas = list(range(m,m+n))
    while True:
        artificial_rows = [i for i,h in enumerate(bas) if h >= m]
        # max objective -sum of artificial variables; Bland entering and leaving.
        enter = next((j for j in range(m+n)
                      if sum(T[i][j] for i in artificial_rows) > (j >= m)), None)
        if enter is None:
            if any(T[i][-1] for i in artificial_rows):
                g = [-sig[j]*sum((T[i][m+j] for i in artificial_rows), F(0))
                     for j in range(n)]
                assert sum(g[i]*b[i] for i in range(n)) < 0
                assert all(g[i] >= a*g[j]+(1-a)*g[l] for i,j,l,a in spl)
                return 'separate', g
            w = [F(0)]*m
            for i,j in enumerate(bas):
                if j < m:
                    w[j] = T[i][-1]
            assert all(v >= 0 for v in w)
            assert split_balance(n,spl,w) == b
            return 'split', w
        _, _, leave = min((row[-1]/row[enter], bas[i], i)
                          for i,row in enumerate(T) if row[enter] > 0)
        row = [x / T[leave][enter] for x in T[leave]]
        T[leave] = row
        for i in range(n):
            z = T[i][enter]
            if i != leave and z:
                T[i] = [a-z*y for a,y in zip(T[i],row)]
        bas[leave] = enter


def split_balance(n, spl, w):
    b = [F(0)]*n
    for (i,j,l,a), z in zip(spl,w):
        b[i] += z
        b[j] -= z*a
        b[l] -= z*(1-a)
    return b



def certificate(points, weights, x):
    """Return exact sparse splits, or a separating separately concave table."""
    x = tuple(map(F,x))
    points = [tuple(map(F,p)) for p in points]
    weights = list(map(F, weights))
    if not x or not points or len(points)!=len(weights) or any(len(p)!=len(x) for p in points):
        raise ValueError("nonempty compatible point dimension and point/weight lists required")
    if any(z<0 for z in weights) or sum(weights)!=1:
        raise ValueError("weights must be nonnegative and sum exactly to 1")
    mu = {}
    for p,w in zip(points,weights):
        if w:
            mu[p]=mu.get(p,0)+w
    pts,pos,spl=grid([x,*mu])
    kind,values=phase1(pts,pos,spl,x,mu)
    if kind=="split":
        rows=[{"from":list(map(str,pts[i])),"to":[list(map(str,pts[j])),list(map(str,pts[k]))],
               "left_probability":str(a),"mass":str(w)}
              for (i,j,k,a),w in zip(spl,values) if w]
        return {"decision":"Jensen holds","grid_nodes":len(pts),"splits":rows}
    z=sum(w*values[pos[p]] for p,w in mu.items())-values[pos[x]]
    assert z>0
    return {"decision":"Jensen fails","strict_gap_on_table":str(z),
            "table":[[list(map(str,p)),str(v)] for p,v in zip(pts,values)]}


def main():
    req=json.load(sys.stdin)
    print(json.dumps(certificate(req["points"],req["weights"],req["query"]),indent=2))


if __name__=="__main__":
    main()
