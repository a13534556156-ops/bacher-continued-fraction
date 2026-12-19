#!/usr/bin/env python3
"""Tanwei #432 exact cuts + high-precision variational diagnostics, no dependencies."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from itertools import product, combinations
from random import Random
from math import log, sqrt

def cutinfo(weights,edges):
    n=len(weights); all_=set(range(n)); M=sum(weights)
    tab={}
    for a in range(1,(1<<n)-1):
        S=frozenset(i for i in range(n) if (a>>i)&1)
        k=min(sum(weights[i] for i in S),sum(weights[i] for i in all_-S))
        cap=sum(c for T,c in edges if T&S and T-S)
        tab[S]=k,cap
    h=min(Q(c,k) for k,c in tab.values())
    return h,tab

def med(f,w):
    order=sorted(range(len(f)),key=lambda i:(f[i],i))
    mass=0; l=None
    for i in order:
        mass+=w[i]
        if l is None and 2*mass>=sum(w):l=f[i]
        if 2*mass>sum(w):return l,f[i]
def psi(t):return t*log(t) if t else 0.0

def Elog(F,E):
    return sum(c*psi(float(max(F[i] for i in S)-min(F[i] for i in S))) for S,c in E)
def optdlog(F,W):
    l,u=map(float,med(F,W))
    FF=list(map(float,F))
    if u>l:
        for _ in range(75):
            a=(u+l)/2
            if a==l or a==u:break
            deriv=sum(w*(1 if a>b else -1)*(1+log(abs(a-b))) for b,w in zip(FF,W))
            if deriv>0:u=a
            else:l=a
    a=(l+u)/2
    return sum(w*psi(abs(a-b)) for b,w in zip(FF,W)),a
def profile(F,W,E,HH=None):
    h,T=cutinfo(W,E) if HH is None else HH
    ord_=sorted(range(len(W)),key=lambda i:(F[i],i))
    loss=Q(0); D1=Q(0); E1=Q(0)
    gaps=[]
    for j in range(1,len(W)):
        U=frozenset(ord_[j:]); g=F[ord_[j]]-F[ord_[j-1]]
        m,c=T[U]
        D1+=g*m; E1+=g*c
        if c!=h*m:loss+=g
        gaps.append((g,c==h*m))
    k,l=med(F,W)
    assert D1==sum(w*abs(z-k) for z,w in zip(F,W))==sum(w*abs(z-l) for z,w in zip(F,W))
    assert E1==sum(c*(max(F[i] for i in S)-min(F[i] for i in S)) for S,c in E)
    assert E1>=h*D1
    if loss<1:
        v=Q(0);F0=[0]*len(W)
        for i,(g,ok) in enumerate(gaps,1):
            if ok:v+=g/(1-loss)
            F0[ord_[i]]=v
        dk,_=med(F0,W)
        ec=sum(c*(max(F0[i] for i in S)-min(F0[i] for i in S)) for S,c in E)
        dc=sum(w*abs(z-dk) for z,w in zip(F0,W))
        assert ec==h*dc
        assert max(abs(a-b) for a,b in zip(F,F0)) <=loss/(1-loss)
    return loss, (Elog(F,E)-float(h)*optdlog(F,W)[0])/float(D1)

def random_cut_checks():
    rng=Random(432)
    ct=[0,0,0]
    for j in range(110):
        n=rng.randrange(3,8)
        W=[rng.randrange(1,6) for _ in range(n)]
        E=[(frozenset([i,rng.randrange(i)]),rng.randrange(1,6)) for i in range(1,n)]
        if j%2:
            E.extend((frozenset(rng.sample(range(n),rng.randrange(2,min(n,4)+1))),rng.randrange(1,4))
                     for _ in range(4))
        hh=cutinfo(W,E)
        for _ in range(20):
            z=[rng.randrange(20) for i in range(n-2)]+[0,20]
            rng.shuffle(z)
            f=[Q(g,20) for g in z]
            loss,s=profile(f,W,E,hh)
            ct[0]+=1;ct[1]+=loss<1
        h,T=hh
        for S,(m,c) in T.items():
            if c!=h*m:continue
            f=[Q(int(j in S)) for j in range(n)]
            loss,s=profile(f,W,E,hh)
            assert loss==0
            assert abs(s-(float(h)*log(2) if 2*sum(W[j] for j in S)==sum(W) else 0))<1e-12
            ct[2]+=1
    return tuple(ct)

def dc(q):
    q=Q(q)
    return D(q.numerator)/D(q.denominator)
def power(x,e):
    return (e*x.ln()).exp() if x else D(0)
def ratio(f,w,E,p):
    f=list(map(dc,f));w=list(map(dc,w));lo=min(f);hi=max(f)
    eta=p-1
    for i in range(220):
        a=(lo+hi)/2
        x=sum(mu*power(a-z,eta) for mu,z in zip(w,f) if a>z)
        y=sum(mu*power(z-a,eta) for mu,z in zip(w,f) if a<z)
        if x>y:hi=a
        else:lo=a
    a=(lo+hi)/2
    den=sum(mu*power(abs(z-a),p) for mu,z in zip(w,f))
    en=sum(dc(c)*power(max(f[i] for i in S)-min(f[i] for i in S),p) for S,c in E)
    return en/den,a

def ppath(a,b,eta):
    a,b=D(a),D(b)
    lo,hi=D(0),D(2)
    def eq(z):return a*power(z,eta)+b*power(z/(2*z+1),eta)-a-b
    while eq(hi)<0:hi*=2
    for _ in range(230):
        t=(lo+hi)/2
        if eq(t)<0:lo=t
        else:hi=t
    t=(lo+hi)/2;p=1+eta;half=D('0.5')
    val=(2*a*power(t,p)+a+b)/(2*a*power(t+half,p)+2*b*power(half,p))
    return t,val
def limitpath(a,b):
    a,b=D(a),D(b);lo,hi=D('1e-80'),D(2)
    def eq(z):return (a+b)*z.ln()-b*(2*z+1).ln()
    while eq(hi)<0:hi*=2
    for _ in range(230):
        t=(lo+hi)/2
        if eq(t)<0:lo=t
        else:hi=t
    t=(lo+hi)/2
    return t,-(1+1/(2*t)).ln()

def path_checks():
    rows=[];audits=0
    with localcontext() as ctx:
        ctx.prec=75
        for a,b in [(1,1),(1,2),(2,1),(1,4),(3,8),(7,1)]:
            W=[a,b,b,a]
            E=[(frozenset((0,1)),a),(frozenset((1,2)),a+b),(frozenset((2,3)),a)]
            t,s=limitpath(a,b)
            h,T=cutinfo(W,E)
            assert h==1
            sharp={S for S,(w,c) in T.items() if w==c}
            known={frozenset([0]),frozenset([3]),frozenset([0,1]),frozenset([2,3])}
            if a<=b:known.add(frozenset([0,3]))
            known|={frozenset(set(range(4))-S) for S in known}
            assert sharp==known
            gg=Q(t).limit_denominator(10**9)
            f=[Q(1),(1+gg)/(1+2*gg),gg/(1+2*gg),Q(0)]
            assert abs(profile(f,W,E,(h,T))[1]-float(s))<1e-13
            for f in product([Q(i,10) for i in range(11)],repeat=4):
                if min(f)!=0 or max(f)!=1:continue
                loss,ss=profile(f,W,E,(h,T))
                if loss:continue
                assert ss>=float(s)-1e-12
                audits+=1
            eps=D('0.0001')
            tt,val=ppath(a,b,eps)
            assert abs((val-1)/eps-s)<D('0.001')
            rows.append((a,b,format(s,'.10f'),format((val-1)/eps,'.10f')))
        assert abs(limitpath(1,1)[1]+((1+D(2).sqrt())/2).ln())<D('1e-60')
        # No balanced cut, strictly nested adjacent small cuts on a 3-path.
        E=[({0,1},1),({1,2},2)];W=[1,1,3]
        phi=(1+D(5).sqrt())/2
        x=Q(phi).limit_denominator(10**12)
        f=[Q(1),1/(x+1),Q(0)]
        val,center=ratio(f,W,E,D('1.0001'))
        assert abs((val-1)*10000+phi.ln())<D('0.001')
        # A two-point median interval, and the strict-median exponential counter.
        E=[({0,1},1)]; f=[0,1]
        for eps in [D('.125'),D('.04'),D('.0125')]:
            for W in [[1,1],[1,2],[2,5]]:
                v,a=ratio(f,W,E,1+eps)
                q=power(D(W[0])/D(W[1]),1/eps)
                exact=power(1+q,eps)/D(W[0])
                assert abs(v-exact)<D('1e-63')
                assert abs(a-1/(1+q))<D('1e-63')
    return rows,audits
def unweighted_normalized():
    E=[]
    for j in range(4):
        E.extend((u,v) for u,v in combinations(range(5*j,5*j+5),2) if (u,v) not in [(5,6),(10,11)])
    E.extend([(0,5),(5,10),(6,11),(10,15)])
    masks=[sum(1<<b for b in range(20) if (min(a,b),max(a,b)) in E) for a in range(20)]
    deg=[z.bit_count() for z in masks]
    assert [sum(deg[j:j+5]) for j in range(0,20,5)]==[21]*4
    vol=cut=old=0
    eq=[]
    for k in range(1,1<<20):
        z=k^(k>>1)
        toggle=z^old
        j=toggle.bit_length()-1
        sg=1 if z&toggle else -1
        cut+=sg*(deg[j]-2*(masks[j]&old).bit_count())
        vol+=sg*deg[j]
        old=z
        den=min(vol,84-vol)
        if not den:continue
        assert cut*21>=den
        if cut*21==den:
            a=[]
            for g in range(4):
                d=(z>>(5*g))&31
                assert d in [0,31]
                if d:a.append(g)
            eq.append(tuple(a))
    assert len(eq)==8
    return len(E),len(eq),(1<<20)-2
if __name__=='__main__':
    print("fixed rational coarea profiles, actual snaps, sharp indicators:",random_cut_checks())
    rows,n=path_checks()
    print("four-path traversals: a,b,exact sigma,numerical symmetric trial",rows)
    print("sharp four-path grid profiles checked:",n)

    print('degree-normalized simple witness edges, sharp sides, enumerated cuts:',unweighted_normalized())
