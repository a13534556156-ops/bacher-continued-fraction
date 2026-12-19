#!/usr/bin/env python3
"""Finite planar sliced W2^2 by analytic angular integration (float, stdlib only).

Functions accept point sequences (x,y) and positive/nonnegative weights.
This integrates the piecewise quadratic angular cost, not an angular grid.
Ordinary double precision: near-coincident breakpoints are not certified.
"""
from math import atan2, cos, isfinite, pi, sin, fsum


def _prepare(points, weights):
    p = [tuple(map(float, x)) for x in points]
    if not p or any(len(x) != 2 or not all(map(isfinite,x)) for x in p):
        raise ValueError('nonempty sequence of finite planar points required')
    a = list(map(float, weights)) if weights is not None else [1.0]*len(p)
    if len(a)!=len(p) or any(not isfinite(z) or z<0 for z in a) or max(a)<=0:
        raise ValueError('weights must be nonnegative, with finite positive total')
    scale=max(a)
    a=[z/scale for z in a]
    total=fsum(a)
    return p,[z/total for z in a]


def _cuts(xs,ys):
    out={0.0,pi}
    for ps in (xs,ys):
        for j,p in enumerate(ps):
            for q in ps[:j]:
                dx,dy=p[0]-q[0],p[1]-q[1]
                if dx or dy:
                    out.add((atan2(dy,dx)+pi/2)%pi)
    return sorted(out)


def _sort(points,angle):
    a,b=cos(angle),sin(angle)
    return sorted(range(len(points)),key=lambda i:a*points[i][0]+b*points[i][1])


def _match(P,Q,a,b,angle):
    I,J=_sort(P,angle),_sort(Q,angle)
    i=j=0
    u,v=a[I[i]],b[J[j]]
    while i<len(I) and j<len(J):
        s=min(u,v)
        if s:
            yield I[i],J[j],s
        u-=s
        v-=s
        if not u:
            i+=1
            if i<len(I):
                u=a[I[i]]
        if not v:
            j+=1
            if j<len(J):
                v=b[J[j]]


def _tensor(P,Q,plan):
    xx,xy,yy=[],[],[]
    for i,j,m in plan:
        dx,dy=P[i][0]-Q[j][0],P[i][1]-Q[j][1]
        xx.append(m*dx*dx)
        xy.append(m*dx*dy)
        yy.append(m*dy*dy)
    return fsum(xx),fsum(xy),fsum(yy)


def _integral(m,a,b):
    xx,xy,yy=m
    mid,half=(a+b)/2,(b-a)/2
    c,s=cos(mid),sin(mid)
    A=xx*c*c+2*xy*c*s+yy*s*s
    B=xx*s*s-2*xy*c*s+yy*c*c
    lam=(2/3)*half**3-(2/15)*half**5+(4/315)*half**7 if half<0.001 else half-sin(2*half)/2
    return A*(2*half-lam)+B*lam


def directional_w2_squared(xs,ys,angle,weights_x=None,weights_y=None):
    """Squared W2 of the projected one-dimensional laws at one angle."""
    P,a=_prepare(xs,weights_x)
    Q,b=_prepare(ys,weights_y)
    xx,xy,yy=_tensor(P,Q,_match(P,Q,a,b,angle))
    c,s=cos(angle),sin(angle)
    return xx*c*c+2*xy*c*s+yy*s*s


def planar_sliced_w2_squared(xs,ys,weights_x=None,weights_y=None):
    """Uniform-angle average (unscaled SW2^2), by analytic integration."""
    P,a=_prepare(xs,weights_x)
    Q,b=_prepare(ys,weights_y)
    cuts=_cuts(P,Q)
    return fsum(_integral(_tensor(P,Q,_match(P,Q,a,b,(l+r)/2)),l,r)
                for l,r in zip(cuts,cuts[1:]))/pi


def planar_sliced_gap_from_plan(xs,ys,plan):
    """Ambient cost of supplied plan minus 2*SW2^2 of its two marginals."""
    P,_=_prepare(xs,None)
    Q,_=_prepare(ys,None)
    plan=[(i,j,float(w)) for i,j,w in plan]
    if not plan or any(not 0<=i<len(P) or not 0<=j<len(Q) or not isfinite(w) or w<0
                       for i,j,w in plan):
        raise ValueError('plan entries must be (valid row, valid column, nonnegative mass)')
    scale=max(w for i,j,w in plan)
    if not scale>0:
        raise ValueError('positive plan mass required')
    plan=[(i,j,w/scale) for i,j,w in plan]
    total=fsum(w for i,j,w in plan)
    plan=[(i,j,w/total) for i,j,w in plan]
    a=[0.0]*len(P)
    b=[0.0]*len(Q)
    for i,j,w in plan:
        a[i]+=w
        b[j]+=w
    original=_tensor(P,Q,plan)
    cuts=_cuts(P,Q)
    ls=[]
    for l,r in zip(cuts,cuts[1:]):
        M=_tensor(P,Q,_match(P,Q,a,b,(l+r)/2))
        ls.append(_integral(tuple(a-b for a,b in zip(original,M)),l,r))
    return 2*fsum(ls)/pi
