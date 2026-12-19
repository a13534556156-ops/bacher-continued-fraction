"""TV #332: rigorous product-shell transport and support-only pair selection."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import comb,isqrt,prod

G=1<<70
@lru_cache(None)
def logred(x):
    r=(x-1)/(x+1);u=r*r;p=r;s=Q(0)
    for j in range(34):
        s+=2*p/(2*j+1);p*=u
    return s,s+2*p/(69*(1-u))
@lru_cache(None)
def logI(x):
    x=Q(x);assert x>0
    if x<1:
        a,b=logI(1/x);return -b,-a
    k=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    d=x/2**k
    while d>2:d/=2;k+=1
    s=d*G;lo=s.numerator//s.denominator
    hi=-((-s.numerator)//s.denominator)
    a,b=logred(Q(lo,G))[0],logred(Q(hi,G))[1];c,e=logred(Q(2))
    return a+k*c,b+k*e
def sqrtI(x):
    x=Q(x);assert x>=0
    n=isqrt((x.numerator*G*G)//x.denominator)
    return Q(n,G),Q(n+1,G)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(c,a):return (c*a[0],c*a[1]) if c>=0 else (c*a[1],c*a[0])
def sumI(a):
    b=(Q(0),Q(0))
    for x in a:b=plus(b,x)
    return b
def KL(P,U):return sumI(mul(p,logI(p/u)) for p,u in zip(P,U) if p)

@lru_cache(None)
def local(block):
    k=len(block);c=Counter(x|y for x,y in product(block,repeat=2))
    assert c.keys()==set(block)
    w={x:Q(n,k*k) for x,n in c.items()}
    base=[Q(1,k)]*k
    mu=KL(w.values(),base)
    sh=sumI(sqrtI(p/k) for p in w.values())
    half=mul(-2,(logI(sh[0])[0],logI(sh[1])[1]))
    diam=sub(logI(max(w.values())),logI(min(w.values())))
    return w,mu,half,diam

def floor(x):
    x=Q(x);return x.numerator//x.denominator

def diag_match(F,m):
    def proj(*B):
        return tuple(sorted({sum(((x>>i)&1)<<j for j,i in enumerate(B)) for x in F}))
    sin={i:proj(i) for i in range(m)}
    edge={};T=1<<(m+16)
    for i,j in combinations(range(m),2):
        p=proj(i,j)
        q=Q(len(sin[i])*len(sin[j]),len(p))
        w=floor(T*logI(q)[0])
        if w>0:edge[i,j]=(w,p)
    @lru_cache(None)
    def best(V):
        if not V:return 0,()
        i=min(V);S=V-{i}
        z=best(S)
        for j in S:
            if (i,j) in edge:
                w,b=best(S-{j})
                z=max(z,(w+edge[i,j][0],((i,j),)+b))
        return z
    pairs=best(frozenset(range(m)))[1]
    used={i for e in pairs for i in e}
    blocks=[((i,),s) for i,s in sin.items() if i not in used]
    blocks+= [(e,edge[e][1]) for e in pairs]
    return sorted(blocks)

def zeta(a,m,inv=False):
    a=list(a);sgn=-1 if inv else 1
    for j in range(m):
        k=1<<j
        for i in range(len(a)):
            if i&k:a[i]+=sgn*a[i^k]
    return a
def ORlaw(F,m):
    n=len(F); c=zeta([int(i in F) for i in range(1<<m)],m)
    o=zeta([x*x for x in c],m,True)
    assert all(p>=0 and (p==0 or i in F) for i,p in enumerate(o))
    return {i:Q(o[i],n*n) for i in F}

def check(F,m,tag):
    P=ORlaw(F,m);n=len(F)
    block=diag_match(F,m)
    M=prod(len(b) for _,b in block);D=logI(Q(M,n))
    mu=sumI(local(b)[1] for _,b in block)
    half=sumI(local(b)[2] for _,b in block)
    low=sub(half,mul(3,D))
    Spread=sum(local(b)[3][1]**2 for _,b in block)
    error=D[1]+sqrtI(D[1]*Spread)[1]
    true=KL(P.values(),[Q(1,n)]*n)
    assert true[1]>=low[0]
    assert max(true[0]-mu[1],mu[0]-true[1])<=error
    # Verify actual pushforward W over F and true Gibbs normalization.
    mu_P=(Q(0),Q(0));kL=Q(0);kH=Q(0);VF=Q(1,M)
    for a,p in P.items():
        W=prod(local(b)[0][sum(((a>>i)&1)<<j for j,i in enumerate(B))] for B,b in block)
        assert p<=Q(M*M,n*n)*W
        mu_P=plus(mu_P,mul(p,logI(W/VF)))
        k0,k1=sqrtI(W*VF);kL+=k0;kH+=k1
    cert=sub(mul(Q(1,2),mu_P),plus(D,(logI(kL)[0],logI(kH)[1])))
    assert cert[0]<=true[1] and cert[1]>=low[0]
    if M==n:assert max(true[0],mu[0])<=min(true[1],mu[1])
    print(tag, "n/M",n,M,"true KL",float(true[0]),"Rényi bound",
          float(low[0]),"actual tilt",float(cert[0]),"calibration radius",float(error))

def bypal(d,k):
    return {sum(x<<(2*i) for i,x in enumerate(row))
            for row in product((1,2,3),repeat=d) if row.count(3)>=k}
def paired(d):
    F={sum(((x>>i)&1)*(3<<(2*i)) for i in range(d)) for x in range(1<<d)}
    A=sum(1<<(2*i) for i in range(d));B=A<<1
    for i in range(d):F.add((A|B)^(1<<(2*i)));F.add((A|B)^(1<<(2*i+1)))
    return F

def symbolic():
    kappa=min(local(B)[2][0]/logI(Q(len(B)))[1] for B in ((0,1),(0,1,3),(1,2,3),(0,1,2,3)))
    assert kappa>Q(".08169")
    ratio=kappa*Q(51,50)-Q(3,50)
    assert Q(2807169,6944990)+Q(1796669,6944990)*ratio>Q(".41023")
    print("width2 every local Half-Rényi/log support >",.08169,".02 density-loss fraction gives restricted >.41023")
    V=local((1,2,3));bit=local((0,1))
    for d in (128,4096):
        j=d.bit_length()-1;w=isqrt(d*j)
        if w*w<d*j:w+=1
        k=(d+2)//3+w
        N=sum(comb(d,i)*2**(d-i) for i in range(k,d+1))
        Delta=logI(Q(3**d,N));R=V[3][1]
        err=Delta[1]+sqrtI(Delta[1]*d*R*R)[1]
        low=d*V[2][0]-3*Delta[1]
        anchor=Q(2**(d-k),N)
        print("bottomless nonproduct d,k",d,k,"Delta",float(Delta[1]),
              "KL bound from half",float(low),"radius",float(err),
              "log anchor coverage cap",float(logI(anchor)[1]))
        if d>=4096:assert low>0 and d*V[1][0]>err
    for b,d in ((8,32),(16,32)):
        n=(2**b-1)**d;M=2**(b*d);Delta=logI(Q(M,n))
        L=b*d*bit[2][0]-3*Delta[1]
        e=Q(1,2*(2**b-1))
        assert L>0
        print("bottomless near half b,d",b,d,"p*-.5",float(e),
              "Delta",float(Delta[1]),"KL half bound/log n",float(L/logI(Q(n))[1]),
              "best anchored coverage",float(Q(2**((b-1)*d),n)))
if __name__=="__main__":
    check(bypal(4,0),8,"bottomless exact")
    check(bypal(5,2),10,"bottomless nonproduct")
    check(paired(8),16,"paired negative")
    # Sandwich control: V^{8} except rows with no full pair, plus the bottom.
    d=8;M=3**d;g=M-2**d;n=g+1;a=Q(g,n)
    Delta=logI(Q(M,g));beta=a*a
    low=plus(sub(mul(d,local((1,2,3))[2]),mul(3,Delta)),logI(1/a))
    h=sumI(mul(-z,logI(z)) for z in (beta,1-beta))
    bound=sub(mul(beta,low),h)
    assert bound[0]>0
    print("proper shell/core sandwich n,M,G",n,M,g,"true-OR lower",float(bound[0]))
    symbolic()
