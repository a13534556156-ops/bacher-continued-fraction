"""TV #328: local zeta certificates, independent full-law and rational controls."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb,prod

@lru_cache(maxsize=None)
def logred(x):
    r=(x-1)/(x+1);z=r*r;p=r;v=Q(0)
    for i in range(32):
        v+=2*p/(2*i+1);p*=z
    return v,v+2*p/(65*(1-z))

@lru_cache(maxsize=None)
def logI(x):
    x=Q(x); assert x>0
    if x<1:
        l,h=logI(1/x);return -h,-l
    k=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    y=x/(2**k)
    while y>2:
        k+=1;y/=2
    # Enclose the normalized argument first: the subsequent Taylor series
    # operates on bounded-denominator rationals even for long binomial laws.
    G=1<<64;v=y*G;lo=v.numerator//v.denominator
    hi=-((-v.numerator)//v.denominator)
    a=logred(Q(lo,G))[0];b=logred(Q(hi,G))[1];l,h=logred(Q(2))
    return a+k*l,b+k*h

def div(P,U):
    pairs=[(p,logI(p/q)) for p,q in zip(P,U) if p]
    return tuple(sum(p*L[j] for p,L in pairs) for j in (0,1))

def pack(x,coords):
    return sum(((x>>i)&1)<<j for j,i in enumerate(coords))

def zeta(a,inv=False):
    a=list(a); b=(len(a)-1).bit_length();sgn=(-1 if inv else 1)
    for i in range(b):
        for j in range(len(a)):
            if (j>>i)&1:a[j]+=sgn*a[j^(1<<i)]
    return a

def convolution(a,b):
    p,q=zeta(a),zeta(b)
    out=zeta([x*y for x,y in zip(p,q)],True)
    assert all(x>=0 for x in out) and sum(out)==sum(a)*sum(b)
    return out

def hist(indices,width):
    c=Counter(indices);return [c[i] for i in range(1<<width)]

def local_certificate(F,D,C,blocks):
    N=len(F);u=[Q(1,N)]*N;Fset=set(F)
    full=hist(F,D)
    raw=convolution(full,full)
    assert all(x in Fset or not n for x,n in enumerate(raw))
    law=[Q(raw[x],N*N) for x in F]
    label={x:pack(x,C) for x in F}
    hs=hist(label.values(),len(C));zs=convolution(hs,hs)
    local=[]
    for B in blocks:
        h=hist((pack(x,C+B) for x in F),len(C)+len(B))
        z=convolution(h,h)
        # OR on enlarged label+block checked against full convolution.
        verify=[0]*len(z)
        for x in F:verify[pack(x,C+B)]+=raw[x]
        assert z==verify
        local.append(z)
    weights={x:prod(Q(k[pack(x,C+B)],zs[label[x]]) for k,B in zip(local,blocks)) for x in F}
    normal=Counter()
    for x in F:normal[label[x]]+=weights[x]
    Qmodel=[Q(zs[label[x]],N*N)*weights[x]/normal[label[x]] for x in F]
    assert all(q>0 for q in Qmodel) and sum(Qmodel)==1
    true=div(law,u);r=div(law,Qmodel)
    cert0=true[0]-r[1];cert1=true[1]-r[0]
    # Direct rational likelihood check of the stated Gibbs witness.
    direct=tuple(sum(p*logI(q/u0)[i] for p,q,u0 in zip(law,Qmodel,u)) for i in (0,1))
    assert max(cert0,direct[0])<=min(cert1,direct[1])
    return law,(cert0,cert1),r,normal,hs,label

def exact_mix(F,C,blocks,law,hs,label):
    labels=[i for i,n in enumerate(hs) if n];N=len(F)
    cond={a:[] for a in labels}
    for a in labels:
        fiber=[x for x in F if label[x]==a]
        for B in blocks:
            h=hist((pack(x,B) for x in fiber),len(B))
            cond[a].append(h)
        assert prod(sum(c>0 for c in h) for h in cond[a])==len(fiber)
    bylab={}
    for a,b in product(labels,repeat=2):
        sl=a|b
        m=[convolution(h,k) for h,k in zip(cond[a],cond[b])]
        bylab.setdefault(sl,[]).append((Q(hs[a]*hs[b],N*N),hs[a]*hs[b],m))
    Qmix=[sum(w*prod(Q(z[pack(x,B)],norm) for z,B in zip(arr,blocks))
              for w,norm,arr in bylab[label[x]]) for x in F]
    assert Qmix==law

def cases():
    F=list(range(16));C=();B=tuple((i,) for i in range(4))
    P,L,R,n,h,a=local_certificate(F,4,C,B)
    exact_mix(F,C,B,P,h,a)
    assert R==(0,0)
    print("cube n=16",float(L[0]),"exact certificate")

    d=4;k=2
    F=list(range(1<<d))+[(1<<(d+k))|((1<<d)-1)|(x<<d) for x in range(1<<k)]
    B=tuple((i,) for i in range(d+k));C=(d+k,)
    P,L,R,n,h,a=local_certificate(F,d+k+1,C,B)
    exact_mix(F,C,B,P,h,a)
    eps=Q(1,5)
    gap=div((Q(1,4),Q(3,4)),(Q(1,2),Q(1,2)))[1]
    assert R[0]>0 and R[1]<eps*eps*k*gap
    print("two-phase absorber n=20",float(L[0]),"residual",float(R[0]),"latent mixture exact")

    # Two incomparable nonempty labels; 2 bits gated on a OR b,
    # one on a AND b; the remaining bit is always free.
    F=[x for x in range(64)
       if (x&3 or not x&12) and (x&3==3 or not x&16)]
    assert len(F)==34
    B=tuple((i,) for i in range(2,6));C=(0,1)
    P,L,R,n,h,a=local_certificate(F,6,C,B)
    exact_mix(F,C,B,P,h,a)
    assert R[0]>0
    print("non-ordinal two-bit label n=34",float(L[0]),"residual",float(R[0]),"latent mixture exact")

    D=10;F=[x for x in range(1<<D) if x.bit_count()>=6]
    B=tuple((i,) for i in range(D))
    P,L,R,n,h,a=local_certificate(F,D,(),B)
    assert n[0]<1 and R[0]>0
    pi=Q(sum(x.bit_count() for x in F),len(F)*D);q=2*pi-pi*pi
    naive=D*div((q,1-q),(Q(1,2),Q(1,2)))[0]
    true_up=div(P,[Q(1,len(F))]*len(F))[1]
    assert naive>true_up
    print("dense genuinely non-product n="+str(len(F)),float(L[0]),
          "support bonus",float(-logI(n[0])[1]),"residual",float(R[0]),
          "unadjusted block-sum overstatement at least",float(naive-true_up))

def binlaw(k,p):
    return tuple(comb(k,i)*p**i*(1-p)**(k-i) for i in range(k+1))

def scaled_absorber():
    d0=div((Q(3,4),Q(1,4)),(Q(1,2),Q(1,2)))[1]
    for d in 16,64,256:
        m=d-(d.bit_length()-1)
        t=Q(1,d+1);v=1-(1-t)**2;theta=t/(2-t)
        base=binlaw(m,Q(1,2));s=binlaw(m,Q(3,4))
        law=tuple((1-theta)*x+theta*y for x,y in zip(base,s))
        r=Q(1,2)+theta/4
        kl=div(law,base);g=div((r,1-r),(Q(1,2),Q(1,2)))
        delta=(v*(kl[0]-m*g[1]),v*(kl[1]-m*g[0]))
        assert 0<delta[0]<delta[1]<t*t*m*d0
        print("absorber d",d,"residual bracketing",float(delta[0]),float(delta[1]),
              "rigorous cap",float(t*t*m*d0))

def density_and_robustness():
    c=Q(32,1053)
    r=Q(11,20)
    a=div((r,1-r),(Q(1,2),Q(1,2)))
    assert a[1]>0
    assert a[1]+logI(Q(4101))[1]/4100<c/4
    # Nonuniform input: its OR can be nearly uniform, but input+output
    # divergence is still above the structural constant.
    vals=[]
    for k in range(1001):
        p=Q(k,1000);o=2*p-p*p
        i=div((p,1-p),(Q(1,2),Q(1,2)))
        j=div((o,1-o),(Q(1,2),Q(1,2)))
        vals.append(i[0]+j[0])
    assert min(vals)>c
    print("1001 one-bit nonuniform controls, min >= ",float(min(vals)),"analytic c =",str(c))
    print("upper-tail families at r=.55, all d multiples of 20 >=4100 satisfy density screen")

if __name__=="__main__":
    cases();scaled_absorber();density_and_robustness()
