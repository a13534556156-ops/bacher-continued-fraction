"""Tanwei #410: stdlib replay; exact rational identities plus 260-digit diagnostics."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod


def cyc(j):
    assert j>=3
    return [(i,(i+1)%j) for i in range(j)]


def all_run_types(j):
    def rec(a,k):
        if len(a)==j:
            yield a,k
            return
        for b in range(k+1):
            yield from rec(a+(b,),max(k,b+1))
    return Counter((k,sum(a[i]!=a[i-1] for i in range(j)))
                   for a,k in rec((0,),1))


def check_partition_exponents():
    bell=(0,1,2,5,15,52,203,877,4140,21147,115975)
    num=0
    for j in range(3,11):
        ct=all_run_types(j)
        assert sum(ct.values())==bell[j]
        assert ct[1,0]==ct[j,j]==1
        num+=sum(ct.values())
        for n in (4,6,8,10):
            ex=lambda k,r:n*k-(n-1)*(j+r)
            assert all(r>=k and ex(k,r)<ex(j,j) for k,r in ct if 1<k<j)
            assert ex(1,0)-ex(j,j)==n-j
    assert num==142414
    print("edge-attribute partitions:",num,"(cycles 3 to 10)")


@lru_cache(None)
def no_contact_blocks(j,k):
    E=cyc(j)
    all_rows=[]
    for wanted in range(1<<j):
        K=[e for i,e in enumerate(E) if wanted>>i&1]
        counts=[Fraction(0) for _ in range(j+1)]
        for active in range(1<<j):
            q=active.bit_count()
            a=[(x,y) for x,y in K if (active>>x&1) and (active>>y&1)]
            if k==1:  # clique base with one looped color
                if not a: counts[q]+=1
                continue
            par=list(range(j))
            def root(v):
                while par[v]!=v:v=par[v]
                return v
            cx=q
            for x,y in a:
                x,y=root(x),root(y)
                if x!=y:
                    cx-=1
                    par[x]=y
            # induced active endpoints must have equal colors along each unwanted edge
            counts[q]+=Fraction(1,k**(q-cx))
        all_rows.append((wanted.bit_count()&1,tuple(counts)))
    return tuple(all_rows)


def t_ie(j,features,decimal=False):
    """features entries = (base color count, number of features, active mass)."""
    cv=lambda c: (Decimal(c.numerator)/Decimal(c.denominator)) if decimal else c
    layers=[]
    for k,m,u in features:
        pows=[u**s*(1-u)**(j-s) for s in range(j+1)]
        layers.append([(-1 if sign else 1,sum(cv(t)*v for t,v in zip(c,pows))**m)
                       for sign,c in no_contact_blocks(j,k)])
    return sum(vals[0][0]*prod(v for sign,v in vals) for vals in zip(*layers))


def tr_host(j,features):
    coords=[(k,u) for k,m,u in features for _ in range(m)]
    words=list(product(*(range(k+1) for k,u in coords)))
    coord_num=[]; den=1
    for k,u in coords:
        choices=(1-u,)+(u/k,)*k
        d=prod(g.denominator for g in choices)
        coord_num.append(tuple(int(d*t) for t in choices))
        den*=d
    mass=[prod(l[x] for l,x in zip(coord_num,w)) for w in words]
    assert sum(mass)==den
    def adjacent(w,z):
        return any(x>0 and y>0 and (k==1 or x!=y)
                   for x,y,(k,u) in zip(w,z,coords))
    rows=[[(b,mass[b]) for b,z in enumerate(words) if adjacent(w,z)] for w in words]
    n=len(words)
    P=[[int(a==b) for b in range(n)] for a in range(n)]
    for _ in range(j):
        Q=[[0]*n for _ in range(n)]
        for d,row in enumerate(P):
            for a,x in enumerate(row):
                for b,y in rows[a]:
                    Q[d][b]+=x*y
        P=Q
    return Fraction(sum(P[i][i] for i in range(n)),den**j)


def direct_check():
    configs=[[(1,3,Fraction(1,4))],
             [(2,2,Fraction(2,5))],
             [(1,2,Fraction(1,5)),(2,1,Fraction(2,5)),(3,1,Fraction(3,7))]]
    for f in configs:
        for j in range(3,8):
            assert t_ie(j,f)==tr_host(j,f)
    print("15 exact rational trace/inclusion-exclusion cross-checks")


def make(n,q,local):
    # p0 = q^(-(n-2)), r0 = q^(-(n-1)); scale c is a rational multiple of r0.
    Q=q**n
    data=[]; measure=Counter()
    for k,c,w in local:
        p=Fraction(k-1,k) if k>=2 else Fraction(1)
        count=int(w*Q/(c*c*p))
        if count:
            data.append((k,count,c))
        if k==1:
            measure[c]+=w
        else:
            plus,minus=Fraction(k-1,k),Fraction(-1,k)
            measure[c*plus]+=w*plus*plus/p
            measure[c*minus]+=w*(k-1)*minus*minus/p
    return data,measure


def diagnostics():
    F=Fraction
    for shape,local in [
        ("all-plus",[(1,F(1),F(1))]),
        ("all-paired",[(2,F(2),F(1))]),
        ("theta=1/3",[(1,F(1),F(1,3)),(2,F(2),F(2,3))]),
        ("two scales",[(1,F(1,2),F(13,16)),(1,F(3,2),F(3,16))]),
        ("three-part",[(3,F(3),F(1))]),
    ]:
        with localcontext() as ctx:
            ctx.prec=260
            n,q=6,10**6
            D=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
            data,mu=make(n,q,local)
            assert sum(mu.values())==1
            f=[(k,m,D(c)/Decimal(q**(n-1))) for k,m,c in data]
            p=1-prod((1-u*u*(1 if k==1 else D(F(k-1,k))))**m for k,m,u in f)
            r=p**(Decimal(n-1)/Decimal(n-2))
            target=[sum(w*x**(j-2) for x,w in mu.items()) for j in range(3,n)]
            target += [1+sum(w*x**(n-2) for x,w in mu.items()),F(1)]
            if shape=="two scales": assert target[:2]==[F(11,16),F(5,8)] and target[3]==2
            if shape=="three-part":
                assert dict(mu)=={F(2):F(2,3),F(-1):F(1,3)}
                assert target==[1,3,5,12,1]
            obs=[t_ie(j,f,decimal=True)/(p*r**(j-2) if j<n else p**j)
                 for j in range(3,n+2)]
            assert all(abs(x-D(y)) < Decimal("0.0001") for x,y in zip(obs,target))
            print(shape, [str(y) for y in target], [f"{x:.7f}" for x in obs])


if __name__=="__main__":
    check_partition_exponents()
    direct_check()
    diagnostics()
