"""TV #324: exact old/new ten-atom comparison on three frozen tight pairs."""
import hashlib,io,itertools,json,math,sys,zipfile
from fractions import Fraction as R
from functools import lru_cache
DATA=[{"screen":0.0000016154884765473554,"opt":0.0000015898750697074249,"q":0.3295970095855319,"p":[0.13048237319886846,0.1461172263679824,0.08611561208536235,0.1461171865360362,0.16392810800428947,0.09508977615909239,0.08611561724611151,0.09508974386410671,0.050944356538150264],"winner":"plain-s10.txt","strip":0,"pair":[1031,1031],"offset":-14112466,"mat":[[[0,-122151614341,-106984704668,-202470301414],[0,-122151614341,-106984704668,-202470301414]],[[0,-39316,-39316,-39316],[0,-39316,-39316,-39316]],[[0,0,0,0],[0,0,0,0]]],"groupsheets":["plain-s10.txt"]},{"screen":0.0000020596871186384647,"opt":0.0000019999153895167154,"q":0.380524714818229,"p":[0.16697058277315718,0.17899838457033584,0.022458858587435238,0.17899837160422907,0.19205078929041441,0.023843189031533554,0.022458794883889126,0.02384318236791929,0.19037784689108633],"winner":"R4-p02.txt","strip":2,"pair":[1230,1230],"offset":-611186,"mat":[[[-2892865844,-120203606727,-111052295750,-189568263733],[-2892865844,-120203606727,-111052295750,-189568263733]],[[0,-14310,-14310,-14310],[0,-14310,-14310,-14310]],[[0,-4805082,-4805082,15501855],[0,-4805082,-4805082,15501855]]],"groupsheets":["R2-p02.txt","R4-p02.txt","R6-p02.txt"]},{"screen":0.000007178912725946951,"opt":0.0000028620237239040947,"q":0.38429170389642203,"p":[0.18222301244903458,0.1831217899039689,0.013495402774364656,0.18584718504288594,0.18676719105558956,0.013723871410342205,0.01379041458863765,0.013848450979385358,0.20718268179579105],"winner":"R5-p03.txt","strip":2,"pair":[1467,1501],"offset":-572401,"mat":[[[-3432785106,-116278421291,-113711506928,-189923648171],[-3410952038,-115252477368,-114610212602,-190170394379]],[[0,-8212,-8212,-8212],[0,-8212,-8212,-8212]],[[0,-5102679,-5102679,16627688],[0,-5090483,-5090483,16627688]]],"groupsheets":["R2-p03.txt","R3-p03.txt","R5-p03.txt","R7-p03.txt"]}]
D=10**15;S=10**11;T=10**7;K=1<<14;Q=1<<28
Bint=76500000000; B=R(Bint,S)
SEL=(1,2,4,5)
ATOMS=((0,0),)+tuple(itertools.product(range(1,4),repeat=2))
SHA="d63b7a6ecab39c20d0a2e7b691bac3b1b0ffc04c6edf47bb51590fe44dc2116c"
def trunc(x,y):return x//y if x>=0 else -((-x)//y)

lo=[0]*(2*K+1);hi=[0]*(2*K+1)
for j in range(K,2*K):
    lo[j+1]=lo[j]+2*D//(2*j+1)
    hi[j+1]=hi[j]+(D*(2*j+1)+2*j*(j+1)-1)//(2*j*(j+1))

@lru_cache(maxsize=300000)
def ll(x):
    k=x.bit_length()-1
    base=1<<k
    j,r=divmod(x*K,base)
    return lo[2*K]*k+lo[j]+r*D//(base*(j+1)),hi[2*K]*k+hi[j]+r*D//(base*j)+1

class Box:
    def __init__(self,a,b=None):self.a=R(a);self.b=R(a if b is None else b)
    def __add__(self,x):
        if not isinstance(x,Box):x=Box(x)
        return Box(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return Box(-self.b,-self.a)
    def __sub__(self,x):return self+-x
    def __rsub__(self,x):return x+-self
    def __mul__(self,x):
        if x>=0:return Box(self.a*x,self.b*x)
        return Box(self.b*x,self.a*x)
    __rmul__=__mul__
    def __truediv__(self,x):return self*R(1,x)
    def mag(self):return max(abs(self.a),abs(self.b))

def log(x):
    x=R(x)
    a,b=ll(x.numerator);c,d=ll(x.denominator)
    return Box(R(a-d,D),R(b-c,D))


@lru_cache(None)
def plog(x):
    x=R(x);k=0
    assert x>0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    def series(x):
        t=(x-1)/(x+1);u=t**2;p=t;a=R(0)
        for j in range(35):
            a+=2*p/(2*j+1);p*=u
        return Box(a,a+2*p/(71*(1-u)))
    return series(x)+k*series(R(2))

def ph(x):return -x*plog(x)-(1-x)*plog(1-x)

def h(x):
    if x==0 or x==1:return Box(0)
    return -x*log(x)-(1-x)*log(1-x)

def make_cost(d):
    (l1,l2),(f1,f2),(w1,w2)=d["mat"]
    b0=ll(T*T)[0]
    out=[]
    for i,j in ATOMS:
        v=T*T+w1[i]*w2[j]
        loghi=0 if v==T*T else ll(v)[1]-b0
        out.append(l1[i]+l2[j]+d["offset"]+trunc(2*S*f1[i]*f2[j],T*T)+1+trunc(2*Bint*loghi,D)+1)
    return tuple(out)

def hfloor(u):
    if u in (0,Q):return 0
    k=ll(Q)[0]
    return trunc(u*(k-ll(u)[1])+(Q-u)*(k-ll(Q-u)[1]),Q)-1

def baseline(c2,v,L,Rt,mu=R(0)):
    # Original C++ rounding is reproduced for mu=0. For positive mu here,
    # use the same rounded g coefficients and an additional exact margin.
    V=sum(v); only=v[0]; mix=[only+v[j] for j in SEL]
    lrest=ll(V-only)[0];g=[]
    for t in range(10):
        lf=-sum(ll(m if t in (0,j) else V-m)[1] for m,j in zip(mix,SEL))
        z=S*lf-2*D*c2[t]+4*Bint*ll(v[t])[0]+4*(S-Bint)*(lrest if t else ll(only)[0])
        g.append(trunc(z,4*D)-1)
    gg=min(g[1:])
    for u in (L,Rt):
        lin=u*g[0]+(Q-u)*gg
        if mu==0 and lin>=0:continue
        val=lin*D+(S-Bint)*Q*hfloor(u)
        if val<mu*Q*S*D:return False
    return True

def sharpened(c2,v,L,Rt,shortcut=True,mu=R(0)):
    if L==0 or Rt==Q:return False
    l,r=R(L,Q),R(Rt,Q);q=(l+r)/2;d=(r-l)/2
    w=sum(v[1:]);sigma=[R(x,w) for x in v[1:]]
    cc=[R(x,2*S) for x in c2]
    hs=-sum(s*log(s) for s in sigma)
    m=[q+(1-q)*sigma[j-1] for j in SEL]
    val=sum(h(x) for x in m)/4-B*(h(q)+(1-q)*hs)-q*cc[0]-(1-q)*sum(s*c for s,c in zip(sigma,cc[1:]))
    deriv=sum((1-sigma[j-1])*log((1-x)/x) for j,x in zip(SEL,m))/4-B*log((1-q)/q)+B*hs-cc[0]+sum(s*c for s,c in zip(sigma,cc[1:]))
    constants=[B*log(sigma[j-1])-cc[j] + (log((1-m[SEL.index(j)])/m[SEL.index(j)])/4 if j in SEL else 0) for j in range(1,10)]
    osc=max(x.b for x in constants)-min(x.a for x in constants)
    ml=[l+(1-l)*sigma[j-1] for j in SEL]
    mr=[r+(1-r)*sigma[j-1] for j in SEL]
    Lip=1/(4*(1-r)*min(ml))
    M=max(R(0),1-B-sum(sigma[j-1]/m0 for j,m0 in zip(SEL,mr))/4)/min(l*(1-l),r*(1-r))
    lam=B-(1/(2*(1+l)) if shortcut else R(1,2))
    low=val.a-d*deriv.mag()-M*d*d/2-(1-l)*(osc+Lip*d)**2/(8*lam)
    return low>=mu


class J:
    # Integers in units 1/D. All endpoints are rounded outward.
    __slots__=("a","b")
    def __init__(self,a,b=None):
        self.a=a
        self.b=a if b is None else b
    @staticmethod
    def rat(a,b=1):
        assert b>0
        return J(a*D//b,-((-a*D)//b))
    def __add__(self,x):
        if isinstance(x,int):x=J.rat(x)
        return J(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return J(-self.b,-self.a)
    def __sub__(self,x):return self+-x
    def __rsub__(self,x):return x+-self
    def __mul__(self,x):
        if isinstance(x,int):
            return J(self.a*x,self.b*x) if x>=0 else J(self.b*x,self.a*x)
        vs=(self.a*x.a,self.a*x.b,self.b*x.a,self.b*x.b)
        return J(min(vs)//D,-((-max(vs))//D))
    __rmul__=__mul__
    def __truediv__(self,x):
        if isinstance(x,int):
            assert x>0
            return J(self.a//x,-((-self.b)//x))
        assert x.a>0
        return self*J(D*D//x.b,-((-D*D)//x.a))

def ilog(n,d):
    a,b=ll(n);c,e=ll(d)
    return J(a-e,b-c)

def jsharp(c2,v,L,Rt,mu):
    if L==0 or Rt==Q:return False
    w=sum(v[1:]);U=L+Rt;V=2*Q
    q=J.rat(U,V);one=J.rat(V-U,V)
    B0=J.rat(Bint,S)
    cc=[J.rat(x,2*S) for x in c2]
    sig=[J.rat(v[k],w) for k in range(1,10)]
    ls=[ilog(v[k],w) for k in range(1,10)]
    lq0=ilog(U,V);lq1=ilog(V-U,V)
    Hq=-q*lq0-one*lq1
    Hs=-sum(x*y for x,y in zip(sig,ls))
    cg=sum(x*y for x,y in zip(sig,cc[1:]))
    F0=J(0);Fp=J(0)
    g=[B0*y-c for y,c in zip(ls,cc[1:])]
    for j in SEL:
        a=U*w+(V-U)*v[j]
        b=V*w-a
        l0=ilog(a,V*w);l1=ilog(b,V*w)
        F0-=J.rat(a,V*w)*l0+J.rat(b,V*w)*l1
        Fp+=(1-sig[j-1])*(l1-l0)
        g[j-1]+=(l1-l0)/4
    value=F0/4-B0*(Hq+one*Hs)-q*cc[0]-one*cg
    derivative=Fp/4-B0*(lq1-lq0)+B0*Hs-cc[0]+cg
    l=J.rat(L,Q);r=J.rat(Rt,Q);d0=J.rat(Rt-L,V)
    ml=[l+(1-l)*sig[j-1] for j in SEL]
    mr=[r+(1-r)*sig[j-1] for j in SEL]
    Lp=J.rat(1)/(4*(1-r)*J(min(x.a for x in ml)))
    Z0=1-B0-sum(sig[j-1]/m for j,m in zip(SEL,mr))/4
    Z=J(max(0,Z0.a),max(0,Z0.b))/J(min((l*(1-l)).a,(r*(1-r)).a))
    osc=J(max(x.b for x in g)-min(x.a for x in g))
    osc1=osc+Lp*d0
    lam=B0-J.rat(1)/(2*(1+l))
    left=value-J(max(abs(derivative.a),abs(derivative.b)))*d0-Z*d0*d0/2-(1-l)*osc1*osc1/(8*lam)
    return left.a*mu.denominator>=mu.numerator*D

def proposals(c2,L,Rt,depth,schedule):
    bias=[0.]+[math.exp(c/(2.*Bint)) for c in c2[1:]]
    rr=bias[:]
    p=(L+Rt)/(2*Q)
    for it in range(48):
        f=(1-p)/sum(rr)
        if it in schedule:
            yield [int(9e16*p)+1]+[int(9e16*f*r)+1 for r in rr[1:]]
        if schedule==ORIG and Rt-L>1 and (it==9 or (it==3 and depth<=4)):return
        for j in SEL:
            z=p+f*rr[j]
            rr[j]=bias[j]*(z/max(1e-20,1-z))**(S/(4*Bint))
ORIG=(3,9,18,33,47)
LONG=(47,)

def tree(c2,L0,R0,kind,schedule=ORIG,mu=R(0)):
    leaf=[0,0];calls=[0,0];deep=0
    def dfs(L,Rt,depth):
        nonlocal deep
        deep=max(deep,depth)
        if L==Rt:return True
        for v in proposals(c2,L,Rt,depth,schedule):
            if kind in (3,4,5) and L>0 and Rt<Q:
                calls[1]+=1
                if (jsharp(c2,v,L,Rt,mu) if kind==5 else sharpened(c2,v,L,Rt,kind==3,mu)):
                    leaf[1]+=1;return True
            else:
                calls[0]+=1
                if baseline(c2,v,L,Rt,mu):
                    leaf[0]+=1;return True
                if kind and L>0 and Rt<Q:
                    calls[1]+=1
                    if sharpened(c2,v,L,Rt,kind==2,mu):
                        leaf[1]+=1;return True
        if Rt-L<=1:return False
        mid=(L+Rt)//2
        return dfs(L,mid,depth+1) and dfs(mid,Rt,depth+1)
    okay=dfs(L0,R0,0)
    return okay,tuple(leaf),tuple(calls),deep

def archive_check(blob):
    assert hashlib.sha256(blob).hexdigest()==SHA
    z=zipfile.ZipFile(io.BytesIO(blob));z=zipfile.ZipFile(io.BytesIO(z.read("certificate/data/mix4042.zip")))
    groups={}
    for name in z.namelist():
        rows=z.read(name).splitlines();n,N,k=map(int,rows[0].split());end=3+3*N
        key=(n,N,tuple(rows[1:end]))
        groups.setdefault(key,[]).append((name,rows[end:]))
    assert len(groups)==46
    for v in DATA:
        ((n,N,M),tails),= [(key,rows) for key,rows in groups.items() if any(name==v["winner"] for name,_ in rows)]
        assert {name for name,_ in tails}==set(v["groupsheets"])
        i,j=v["pair"]
        mats=[[list(map(int,M[2+3*k+x].split())) for k in (i,j)] for x in range(3)]
        assert mats==v["mat"]
        totals=[]
        for name, rows in tails:
            for p in range(len(rows)//6):
                val=rows[6*p+5].split()
                totals.append((int(val[i])+int(val[j]),name,p))
        assert v["offset"]==max(t[0] for t in totals)
        assert (v["offset"],v["winner"],v["strip"]) in totals
    print("Pinned ZIP and all 46 group keys checked; exact selected matrices and maximum offsets verified.")

if __name__=="__main__":
    if '--archive-stdin' in sys.argv:archive_check(sys.stdin.buffer.read())
    for dd in DATA:
        c2=make_cost(dd)
        ctr=int(round(dd["q"]*Q))
        print(dd["winner"],dd["pair"],"c2",c2,"center",ctr,flush=True)
        for lab,L,U,sk in (("center",ctr-Q//128,ctr+Q//128,LONG),("whole",0,Q,ORIG)):
            results=[tree(c2,L,U,i,sk) for i in (0,1,2,3,4,5)]
            assert all(v[0] for v in results)
            print(lab, L,U, "(success, accepted old/new, trial old/new, depth)",results,flush=True)

    for K0,dd in enumerate(DATA):
        target=[R(15,10**7),R(19,10**7),R(28,10**7)][K0]
        ceiling=[R(160,10**8),R(201,10**8),R(288,10**8)][K0]
        # True (not rounded-up archive) costs, rigorous log brackets.
        pair=dd["mat"]
        cactual=[]
        for i,j in ATOMS:
            l0=R(pair[0][0][i]+pair[0][1][j]+dd["offset"],2*S)
            ff=R(pair[1][0][i]*pair[1][1][j],T*T)
            zz=1+R(pair[2][0][i]*pair[2][1][j],T*T)
            cactual.append(l0+ff+B*plog(zz))
        q=R(round(dd["q"]*10**8),10**8)
        weights=[int(round(p*10**8)) for p in dd["p"]]
        weights[-1]+=10**8-sum(weights)
        p=[R(v,10**8) for v in weights]
        vals=[q]+[(1-q)*x for x in p]
        marg=[q+vals[i] for i in SEL]
        hh=-sum(x*plog(x) for x in vals)
        point=sum(ph(x) for x in marg)/4-B*hh-sum(x*c for x,c in zip(vals,cactual))
        assert point.b<ceiling
        c2=make_cost(dd)
        stats=[tree(c2,0,Q,i,ORIG,target) for i in (0,2,3,4,5)]
        assert all(row[0] for row in stats)
        print(dd["winner"], "rigorous full interval min bracket", target, ceiling,
              "(success, accepted old/new, trial old/new, depth)",stats,flush=True)

        ctr=int(round(dd["q"]*Q))
        witnessed=[]
        for pow0 in range(6,18):
            d=Q>>pow0
            vals=(ctr-d,ctr+d)
            vv,=list(proposals(c2,*vals,0,LONG))
            left,right=vals
            old=baseline(c2,vv,left,right,target)
            new=sharpened(c2,vv,left,right,True,target)
            if new and not old:witnessed.append((left,right,Q))
        assert bool(witnessed)==(K0<2)
        print('common-reference strict non-pass/pass witness:',
              witnessed[0] if witnessed else 'none on 12 tested centered windows',flush=True)

if __name__=='__main__' and '--bench' in sys.argv:
    
    import time,statistics
    for kind in (0,3,5):
     results=[]
     for _ in range(9):
      ll.cache_clear()
      t0=time.perf_counter()
      rows=[tree(make_cost(a),0,Q,kind,ORIG) for a in DATA]
      t1=time.perf_counter()
      assert all(z[0] for z in rows)
      i=ll.cache_info()
      results.append((t1-t0,i.misses+i.hits,i.misses))
     print(kind,'median sec',round(statistics.median(z[0] for z in results),6),'log calls and unique counts',results[0][1:],flush=True)
    