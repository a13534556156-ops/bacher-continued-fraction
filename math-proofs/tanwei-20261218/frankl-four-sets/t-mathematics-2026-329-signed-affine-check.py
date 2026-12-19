"""TV #329: exact signed-linear obstruction and pair-block rescue controls."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb,isqrt

@lru_cache(maxsize=None)
def logred(x):
    z=(x-1)/(x+1);zz=z*z;p=z;s=Q(0)
    for j in range(32):
        s+=2*p/(2*j+1);p*=zz
    return s,s+2*p/(65*(1-zz))

@lru_cache(maxsize=None)
def logs(x):
    x=Q(x);assert x>0
    if x<1:
        l,h=logs(1/x);return -h,-l
    k=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    y=x/2**k
    while y>2:y/=2;k+=1
    G=1<<64;v=y*G;lo=v.numerator//v.denominator
    hi=-((-v.numerator)//v.denominator)
    a=logred(Q(lo,G))[0];b=logred(Q(hi,G))[1];ll,hh=logred(Q(2))
    return a+k*ll,b+k*hh

def entropy(p):
    return tuple(sum(-x*logs(x)[1-j] for x in p if x) for j in (0,1))
def di(p,u):
    return tuple(sum(x*logs(x/y)[j] for x,y in zip(p,u) if x) for j in (0,1))
def compressed_mask(x,d,bit):
    return sum(((x>>i)&1)<<(2*i+bit) for i in range(d))
def family(d,k):
    A=compressed_mask((1<<d)-1,d,0)
    B=A<<1
    L=tuple(3*compressed_mask(x,d,0) for x in range(1<<d))
    tail=tuple(x for x in range((1<<d)-1) if x.bit_count()>=k)
    H=tuple(A|compressed_mask(x,d,1) for x in tail)+tuple(B|compressed_mask(x,d,0) for x in tail)
    return L,H
def val(d,k):
    S=sum(comb(d,i) for i in range(k,d))
    N=2**d+2*S
    t=Q(2*S,N)
    b=(1+Q(sum(i*comb(d,i) for i in range(k,d)),d*S))/2
    p=(1-t)/2+t*b
    q=2*p-p*p
    s=(q-Q(1,2))/(b-Q(1,2))
    assert 0<t<Q(1,2) and 0<s<=1
    assert (1-s)/2+s*b==q
    return N,t,b,p,q,s
def exact_small(d,k):
    L,H=family(d,k);F=L+H;S=set(F)
    assert len(S)==len(F) and not set(L)&set(H)
    N,t,b,p,q,s=val(d,k)
    assert N==len(F) and len(H)==t*N
    C=Counter(x|y for x,y in product(F,repeat=2))
    assert set(C)==S
    P={x:Q(n,N*N) for x,n in C.items()}
    Qmodel={x:(1-s)/len(L) for x in L}
    Qmodel.update({x:s/len(H) for x in H})
    assert sum(Qmodel.values())==1
    for i in range(2*d):
        assert Q(sum((x>>i)&1 for x in F),N)==p
        assert sum(w for x,w in P.items() if (x>>i)&1)==q
        assert sum(w for x,w in Qmodel.items() if (x>>i)&1)==q
        for j in range(i):
            dis=Q(sum(((x>>i)^(x>>j))&1 for x in F),N)
            assert dis>0
            assert (dis<Q(1,4))==(i//2==j//2)
    true=di(tuple(P[x] for x in F),[Q(1,N)]*N)
    do=di((s,1-s),(t,1-t))
    assert do[1]<logs(1/t)[0]
    diag=lambda x:sum(((x>>(2*i))&3)==3 for i in range(d))
    norm=Q(sum(3**diag(x) for x in F),N)
    mu=sum(w*diag(x) for x,w in P.items())
    assert norm<=Q(3*4**d,N)
    assert mu>=(1-t)**2*Q(3,4)*d
    S0=mu*logs(3)[0]-logs(norm)[1]
    score0=(1-t)**2*Q(3,4)*d*logs(3)[0]-logs(Q(3*4**d,N))[1]
    assert S0>=score0
    pair=[]
    for i in range(d):
        r=tuple(sum(w for x,w in P.items() if (x>>(2*i))&3==j) for j in range(4))
        pair.append(r)
    assert all(r==pair[0] for r in pair)
    pairlower=logs(Q(N))[0]-d*entropy(pair[0])[1]
    assert pairlower<true[1]
    print("small",d,k,N,"p",p,"true",float(true[0]),"KL matching law",float(do[1]),
          "AND certificate",float(S0),"pair entropy bound",float(pairlower))
def asymptotic_control(j):
    d=1<<j
    r=isqrt(d*j)
    if r*r<d*j:r+=1
    k=d//2+r
    N,t,b,p,q,s=val(d,k)
    assert k<=3*d//4
    assert t<=Q(2,d*d)
    eps=Q(r,d)
    assert t<=eps
    assert b>=Q(3,4)+eps/2
    assert q<=Q(3,4)+t/2<=b
    upper=logs(1/t)[1]
    ln_d=logs(Q(d))
    lower=Q(1,2)*ln_d[0]-ln_d[1]**2/(2*d)-Q(2,d)
    claim=logs(Q(3,2))[1]+logs(Q(d+1))[1]+Q(8,3)*(j+1)
    assert upper<claim
    quad=(1-t)**2*Q(3,4)*d*logs(Q(3))[0]-logs(Q(3*4**d,N))[1]
    assert quad>upper
    print("large d",d,"k",k,"p-.5",float(p-Q(1,2)),"affine interval",
          float(lower),float(upper),"quadratic certificate",float(quad))
if __name__=="__main__":
    for d,k in ((4,3),(6,5),(8,7)):exact_small(d,k)
    for j in (8,9,10,11):asymptotic_control(j)
