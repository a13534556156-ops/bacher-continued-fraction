"""TV #327: exact finite and asymptotic obstruction/signed-repair controls."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb

@lru_cache(maxsize=None)
def logred(x):
    z=(x-1)/(x+1);v=z*z;u=z;s=Q(0)
    for j in range(32):
        s+=2*u/(2*j+1);u*=v
    return s,s+2*u/(65*(1-v))

@lru_cache(maxsize=None)
def logs(x):
    x=Q(x)
    if x<1:
        l,h=logs(1/x)
        return -h,-l
    k=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    y=x/(2**k)
    while y>2:
        y/=2;k+=1
    l,h=logred(y);a,b=logred(Q(2))
    return l+k*a,h+k*b

def offsets(seed,m,d):
    return tuple(sum(x<<(m*i) for i,x in enumerate(row))
                 for row in product(seed,repeat=d))
def materialize(seed,dim,j):
    m=len(seed);d=m**j
    L=offsets(seed,dim,d)
    A=(1<<(dim*d))-1
    mark=1<<(dim*(2*d-j))
    H=tuple(mark|A|(x<<(dim*d)) for x in offsets(seed,dim,d-j))
    return d,L,H,A,mark
def kl_interval(P,U):
    lo=hi=Q(0)
    for s,w in P.items():
        if w:
            a,b=logs(w/U[s]);lo+=w*a;hi+=w*b
    return lo,hi

def check_branch(seed,dim,j,explicit_minimal=False):
    d,L,H,A,mark=materialize(seed,dim,j)
    F=L+H;S=set(F);N=len(F)
    cnt=Counter();inside=Counter()
    cols=Counter()
    for x in F:
        for b in range(mark.bit_length()):
            if (x>>b)&1:cols[b]+=1
        for y in F:
            z=x|y;assert z in S
            cnt[z]+=1
            if x&mark and y&mark:inside[z]+=1
            if not (x&mark or y&mark):assert not z&mark
            elif bool(x&mark)!=bool(y&mark):assert z==(x if x&mark else y)
    assert N==len(S)
    J=Q(len(H),N);assert J==Q(1,d+1)
    p0=max(Q(sum((x>>b)&1 for x in seed),len(seed)) for b in range(dim))
    pstar=max(Q(i,N) for i in cols.values())
    assert pstar==J+(1-J)*p0
    lowmass=(1-J)**2
    assert sum(cnt[x] for x in L)==N*N*lowmass
    P={s:Q(v,N*N) for s,v in cnt.items()}
    U={s:Q(1,N) for s in F}
    # Exact stochastic lift: move the all-low pair up to a uniform high draw.
    # Pointwise order uses x subset A subset every high row.
    assert all((x&~A)==0 for x in L) and all((x&A)==A for x in H)
    lift={x:P[x]+lowmass/len(H) for x in H}
    seed_law={z:Q(c,len(seed)**2) for z,c in Counter(x|y for x in seed for y in seed).items()}
    for x,c in inside.items():
        assert lift[x]==(1-J*J)/len(H)+Q(c,N*N)
    assert sum(lift.values())==1
    d0=kl_interval(seed_law,{x:Q(1,len(seed)) for x in seed})
    l,h=kl_interval(P,U)
    U_H={x:Q(1,len(H)) for x in H}
    dl,dh=kl_interval(lift,U)
    assert l>=lowmass*d*d0[1]
    cap=logs(1/J)[1]+J*J*logs(Q(len(H)))[1]
    assert dh<cap
    # Two deterministic non-product couplings: reversal, and one-row rotation.
    for coupled in (F[::-1],F[1:]+F[:1]):
        up=Counter(x|y for x,y in zip(F,coupled) if (x|y)&mark)
        a=Q(sum(up.values()),N);assert a<=2*J
        T={x:Q(up[x],N)+(1-a)/len(H) for x in H}
        assert sum(T.values())==1
        lo_u,hi_u=kl_interval(T,U)
        assert hi_u<logs(1/J)[1]+2*J*logs(Q(len(H)))[1]
    # Positive Gibbs tilts can never exceed the domination cap.
    # A signed single-coordinate tilt always recovers a linear amount:
    # exp(g)=2 for this seed coordinate when active, else 1.
    i=next(i for i in range(dim) if 0<sum((x>>i)&1 for x in seed)<len(seed))
    p=Q(sum((x>>i)&1 for x in seed),len(seed))
    low_scores={x:sum((x>>(i+dim*k))&1 for k in range(d)) for x in L}
    M=(1+p)**d
    assert sum(2**b for b in low_scores.values())/Q(len(L))==M
    assert sum(P[x]*low_scores[x] for x in L)==lowmass*d*(2*p-p*p)
    # upper scores all log(M), so normalized exponential partition is one.
    reward=(2*p-p*p)*logs(Q(2))[0]-logs(1+p)[1]
    if p<=Q(3,4):assert reward>0
    if explicit_minimal:
        assert all(any((x^(1<<i)) in S for x in F) for i in cols)
    print("m,j,d,n,p*",len(seed),j,d,N,str(pstar),"D low-to-true-lb",float(lowmass*d*d0[0]),
          "actual",float(l),"monotone upper",float(cap))
    return N

def compare_thresholds(d):
    # Boolean seed, high rank event on A at midpoint 5/8.
    a=(5*d+7)//8
    E=sum(Q(comb(d,i),2**d) for i in range(a,d+1))
    F=sum(Q(comb(d,i)*3**i,4**d) for i in range(a))
    J=Q(1,d+1)
    gamma=J+(1-J)*E
    eta=1-(1-J)**2*F
    D=eta*logs(eta/gamma)[0]+(1-eta)*logs((1-eta)/(1-gamma))[0]
    # rigorous true lower and monotone-adversary upper; n_H=2^(d-log_2 d).
    k=d.bit_length()-1
    cap=logs(1/J)[1]+J*J*(d-k)*logs(Q(2))[1]
    seed,seedhi=kl_interval({0:Q(1,4),1:Q(3,4)},{0:Q(1,2),1:Q(1,2)})
    signed=(1-J)**2*d*seed
    assert D<cap
    if d>=64:assert signed>cap
    print("d",d,"monotone interval",float(D),float(cap),
          "signed Gibbs certificate",float(signed))

if __name__=="__main__":
    assert sum(check_branch((0,1),1,j,True) for j in (1,2,3))==314
    check_branch((0,1,3),2,1)
    for d in 16,64,256,1024:
        compare_thresholds(d)
