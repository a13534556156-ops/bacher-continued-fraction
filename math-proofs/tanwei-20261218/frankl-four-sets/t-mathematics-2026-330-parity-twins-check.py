"""TV #330 parity-twin entropy obstruction, exact closure and OR checks."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

def zeta(a,k,inverse=False):
    a=list(a);s=-1 if inverse else 1
    for i in range(k):
        step=1<<i
        for start in range(0,len(a),step*2):
            for j in range(start+step,start+step*2):a[j]+=s*a[j-step]
    return a
def union_counts(a,k):
    N=zeta(a,k)
    return N,zeta((v*v for v in N),k,True)

@lru_cache(maxsize=None)
def log0(x):
    z=(x-1)/(x+1);a=z*z;p=z;y=Q(0)
    for j in range(32):
        y+=2*p/(2*j+1);p*=a
    return y,y+2*p/(65*(1-a))
def logI(x):
    x=Q(x);y=x;k=0
    while y>2:y/=2;k+=1
    l0,l1=log0(y);s0,s1=log0(Q(2))
    return l0+k*s0,l1+k*s1
def g(x):
    if not x:return Q(0),Q(0)
    a,b=logI(x)
    return x*a,x*b

def M(t):
    return 7**t-4**t+(2**(t-1) if t%2==0 else 0)+2**(t+1)+1
def hu(t):
    return 2*(1+3**t-2**(t-1)),2*3**t

def ownproof(t):
    x,y=M(t),M(t+1)
    a,b=hu(t)
    assert 3*a>=2*b
    assert 7*(x+a+1)<=17*7**t
    assert 7*(y-1)>=33*7**t
    lo=Q(2*a,x+a+1)-Q(2*b,y-1)
    assert lo>0
    return lo

def check(m,brute=False):
    k=2*m;nU=1<<k
    va=(1<<(2*m))-1;B=sum(1<<(2*i) for i in range(m-1))
    H1=B|(1<<(2*m-2));H2=B|(1<<(2*m-1))
    R=sum(3<<(2*i) for i in range(1,m-1))|(1<<(2*m-2))
    za=R|1;zb=za|2
    base=[0]*nU
    for X in range(nU):
        if X==0 or X==B:
            base[X]=1;continue
        if all((X>>(2*i))&3 for i in range(m)) and any((X>>(2*i))&3==3 for i in range(m-1)):
            base[X]=1
    assert not base[R]
    arrays=[];pref=[];before=[];out=[];full=[]
    for parity in (0,1):
        row=base.copy()
        for s in product((0,1),repeat=m):
            if sum(s)%2==parity:
                v=sum(1<<(2*i+x) for i,x in enumerate(s))
                assert not row[v];row[v]=1
        b,c=union_counts(row,k);before.append(c)
        assert all(p==0 or row[i] for i,p in enumerate(c))
        row[R]=1
        b,c=union_counts(row,k);pref.append(b);out.append(c);full.append(row)
        assert all(p>=0 and (p==0 or row[i]) for i,p in enumerate(c))
        assert sum(row)==3**m-2**m+3
        if brute:
            brute_c=[0]*nU
            F=[i for i,v in enumerate(row) if v]
            for x in F:
                for y in F:brute_c[x|y]+=1
            assert brute_c==c
    N=3**m-2**m+3
    for i in range(nU):
        if i.bit_count()>=m+1:assert pref[0][i]==pref[1][i]
        assert out[0][i]-before[0][i]==out[1][i]-before[1][i]
    assert pref[0][H1]==3 and pref[1][H1]==2
    assert pref[0][H1]**2-pref[1][H1]**2==5
    # Pair-m flip is an exact unperturbed mass histogram symmetry.
    def flip(x):
        a=1<<(2*m-2);b=2*a
        return (x&~(a|b)) | ((x&a)<<1) | ((x&b)>>1)
    assert all(before[0][x]==before[1][flip(x)] for x in range(nU))
    assert [i for i in range(nU) if out[0][i]!=before[0][i] and before[0][i]!=before[1][i]]==[za,zb]
    t=m-2;s=(-1)**t
    for i,r,sgn,a in zip((za,zb),(t,t+1),(s,-s),hu(t)):
        assert before[0][i]==M(r)+sgn and before[1][i]==M(r)-sgn
        assert out[0][i]==M(r)+a+sgn and out[1][i]==M(r)+a-sgn
    Dlo=Dhi=Q(0)
    for i in (za,zb):
        for v,sgn in ((out[0][i],s),(out[1][i],-s),(before[0][i],-s),(before[1][i],s)):
            a,b=g(v)
            Dlo+=a if sgn==1 else -b;Dhi+=b if sgn==1 else -a
    assert Dlo>ownproof(t)
    if m==3:
        L=sum(x*x for x in out[0]);R2=sum(x*x for x in out[1])
        assert L==R2
        print("r=2 same OR collision probability",Q(L,N**4))
    print("m",m,"r",m-1,"N",N,
          "pre rows",[(before[0][i],before[1][i]) for i in (za,zb)],
          "bumps",hu(t),"cert lower",float(ownproof(t)/N**2),
          "actual abs entropy diff",float(Dlo/N**2),float(Dhi/N**2))
if __name__=="__main__":
    for m in range(3,10):check(m,brute=m<=5)
