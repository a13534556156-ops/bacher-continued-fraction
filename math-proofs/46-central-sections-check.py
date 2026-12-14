"""T46: Exact rational checks of central sections in the examples.
Only the reduced dimension d=k+1 needs testing. The all-sections proof is analytic.
Python >=3.10, standard library. No floating-point arithmetic, no LP solver.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd

def section(t,s):
    """Section by t^perp of conv(e_i,-e_i/s). Enumerate original
    on-plane vertices and EVERY crossing segment, not using the bound."""
    d=len(t);k=d-1;J=range(d)
    u,v=s.numerator,s.denominator
    verts=[(i,z,z*t[i]) for i in J for z in (u,-v)]
    cand={((0,)*d,1)}
    for i,a,p in verts:
        if p==0:cand.add((tuple(a*int(i==l) for l in J),u))
        if p<=0:continue
        for j,b,q in verts:
            if q>=0:continue
            nums=tuple(-q*a*int(i==l)+p*b*int(j==l) for l in J)
            cand.add((nums,u*(p-q)))
    h=[Q(0)]*d
    for z,D in cand:
        assert sum(a*b for a,b in zip(z,t))==0
        assert v*sum(max(r,0) for r in z)+u*sum(max(-r,0) for r in z)<=v*D
        assert -v*D<=u*sum(z)<=u*D
        for i in J:h[i]=max(h[i],Q(d*z[i]-sum(z),D*k))
    mean=sum(h)/d
    sharp=(k+Q(1,k)/s)/d
    assert mean<=sharp,(t,s,mean,sharp)
    y=[Q(k,d)*(mean-a) for a in h]
    assert sum(y)==0
    assert all(Q(d,k)*y[i]+h[i]==mean for i in J)
    return h,mean,y

def omitted(s,d):
    k=d-1;J=range(d);hstar=(k+Q(1,k)/s)/d
    yy=[]
    for i in J:
        t=tuple(int(i==l) for l in J)
        h,mean,y=section(t,s)
        assert h[i]==Q(1,k)/s and all(h[l]==1 for l in J if l!=i)
        assert mean==hstar
        yy.append(y)
    # Apply the averaging argument to the d boundary vertices b_j=e_j.
    for j in J:
        p=[sum(yy[i][l]+(int(l==j) if i!=j else -Q(int(l!=j),k)/s)
               for i in J)/d for l in J]
        assert all(p[l]==sum(r[l] for r in yy)/d-Q(1,k*d)/s+hstar*int(l==j)
                   for l in J)
        assert -1/s<=sum(p)<=1
        assert all((d*p[l]-sum(p))/k<=hstar for l in J)

if __name__=='__main__':
    total=0
    for d in range(2,8):
        ts=[t for t in combinations_with_replacement(range(-3,4),d)
            if gcd(*t)==1 and t<=tuple(-j for j in reversed(t))]
        results=[]
        for s in map(Q,['1','3/2','2','3','9']):
            omitted(s,d)
            rows=[section(t,s)[1] for t in ts]
            assert max(rows)==(d-1+Q(1,d-1)/s)/d
            results.append(str(max(rows)))
            total+=len(ts)
        print('k=',d-1,'planes per s=',len(ts),'maxima',results)
    print('total plane/s cases',total)

