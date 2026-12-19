#!/usr/bin/env python3
"""TV #445. High-p coefficient replays, standard-library Decimal."""
from decimal import Decimal as D, localcontext

def ray(p,x,mass,edges,diam):
    a=min(x);b=max(x)
    for _ in range(252):
        v=(a+b)/2
        der=sum(m*(abs(v-u)**(p-1))*(1 if v>=u else -1) for m,u in zip(mass,x))
        if der<0:a=v
        else:b=v
    z=(a+b)/2
    E=sum(c*(abs(x[i]-x[j])/ell)**p for i,j,c,ell in edges)
    Q=sum(m*(abs(u-z)/(diam/2))**p for m,u in zip(mass,x))
    return E/Q

def moments(y,A,B,m,edges,diam):
    l=[-2*y[i]/diam for i in A]
    r=[ 2*y[i]/diam for i in B]
    L=[m[i]*u.exp() for i,u in zip(A,l)]
    R=[m[i]*u.exp() for i,u in zip(B,r)]
    x=[(y[j]-y[i])/ell for i,j,c,ell in edges]
    X=[w*u.exp() for (i,j,w,ell),u in zip(edges,x)]
    sg=(sum(R)/sum(L)).ln()/2
    P=sum(X)/(2*(sum(L)*sum(R)).sqrt())
    sq=lambda w,s:sum(a*b*b for a,b in zip(w,s))/sum(w)
    S=P*((sq(L,[u+sg for u in l])+sq(R,[u-sg for u in r]))/4-sq(X,x)/2)
    return P,S

def diam2_path(c1,c2,m1,m2):
    G=(c1*c2).sqrt()
    # All normalized terminal y are zero.
    return [D(0),D(1),D(2)],[D(0),(G/c1).ln(),D(0)],[m1,D(1),m2],[(0,1,c1,D(1)),(1,2,c2,D(1))],[0],[2],D(2)

def double_star(a,b):
    G=(D(a)*b)**(D(1)/3)
    s=a+b
    x=[D(0)]*a+[D(3)]*b+[D(1),D(2)]
    y=[D(0)]*s+[(G/a).ln(),(D(b)/G).ln()]
    edges=[(i,s,D(1),D(1)) for i in range(a)]+[(s,s+1,D(1),D(1))]+[(s+1,j,D(1),D(1)) for j in range(a,s)]
    return x,y,[D(1)]*(s+2),edges,list(range(a)),list(range(a,s)),D(3)

def marked_star(r,s,t):
    # One cheap leaf, r equal expensive leaves.
    # All terminal y are zero in the anchor gauge.
    x=[D(0),D(1)]+[D(2)]*r
    y=[D(0),(D(r)*t/s).ln()/2]+[D(0)]*r
    m=[D(1)]*(r+2)
    edges=[(0,1,s,D(1))]+[(1,i,t,D(1)) for i in range(2,r+2)]
    return x,y,m,edges,[0],list(range(2,r+2)),D(2)

with localcontext() as c:
    c.prec=82
    eps=D('1e-70')
    cases=[
        diam2_path(D(1),D(1),D(4),D(1)/4),
        diam2_path(D(4),D(1)/4,D(1),D(1)),
        double_star(4,4),double_star(1,16),
        marked_star(1,D(1),D(4)),marked_star(16,D(1),D(4))]
    res=[moments(y,A,B,m,e,D0) for x,y,m,e,A,B,D0 in cases]
    lg=D(4).ln()
    assert abs(res[0][0]-1)<eps and abs(res[1][0]-1)<eps
    assert abs(res[0][1]-lg*lg/2)<eps and abs(res[1][1]+lg*lg/2)<eps
    assert abs(res[2][0]-res[3][0])<eps and res[2][1]<0<res[3][1]
    assert abs(res[4][0]-2)<eps and abs(res[5][0]-2)<eps
    assert abs(res[5][1]-res[4][1]+lg*D(16).ln()/2)<eps
    # Coefficient gauge invariance is diagnostic only at the leading optimizer.
    for (x,y,m,e,A,B,D0),(P,S) in zip(cases,res):
        yy=[b+D('2.25')*a-D('3.125') for a,b in zip(x,y)]
        PP,SS=moments(yy,A,B,m,e,D0)
        assert abs(PP-P)+abs(SS-S)<eps
    for p in (64,128,256,512,1024,2048):
        out=[]
        for (x,y,m,e,A,B,D0),(P,S) in zip(cases,res):
            W=ray(p,[u+v/p for u,v in zip(x,y)],m,e,D0)
            est=p*(W-P)
            assert abs(est-S)<D(80)/p
            out.append((round(P,8),round(S,8),round(est,8)))
        print(p,out)
    print("36 high-p Rayleigh replays, 6 gauge/control cases, 3 distinct separation mechanisms.")
