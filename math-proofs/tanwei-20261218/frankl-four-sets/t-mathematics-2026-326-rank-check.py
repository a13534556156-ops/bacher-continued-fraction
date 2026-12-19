"""TV #326 independent exact checks. Standard Python only, no author code."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
import sys

@lru_cache(maxsize=None)
def reduced(x):
    assert Q(1) <= x <= Q(2)
    r=(x-1)/(x+1); b=r*r; p=r; s=Q(0)
    for j in range(32):
        s+=2*p/(2*j+1); p*=b
    return s, s+2*p/(65*(1-b))

@lru_cache(maxsize=None)
def logs(x):
    x=Q(x)
    assert x>0
    if x<1:
        lo,hi=logs(1/x)
        return -hi,-lo
    k=0
    while x>2:
        x/=2
        k+=1
    lo,hi=reduced(x)
    ll,hh=reduced(Q(2))
    return lo+k*ll,hi+k*hh

p=Q(".4042"); K=Q("1.389"); rho=Q(".000002")
A=p*K/(K-rho); C=p*Q(".889")/(K-rho); E=p/(K-rho)
u,v=Q(39,25),Q(32,25)
u0,u1=logs(u); v0,v1=logs(v); h0,h1=logs(Q(2))

def alpha(q):return (2-q)*u0-(u-1)
def beta(q):return (3-q)*v0/2-(v-1)
def slack(q):return A+(C*alpha(q)+E*beta(q))/(2*h1)-q

def constants():
    q=Q(".43702")
    assert A==Q(2807169,6944990)
    assert alpha(q)>0 and beta(q)>0
    assert slack(q)>0
    q=Q(".410")
    assert slack(q)/(C+E) > Q(".0545")
    q=Q(".430")
    assert slack(q)/(C+E) > Q(".0141")
    q=Q(".501")
    # Projected lower D/H in the two-layer obstruction of the paper:
    assert alpha(q)*Q(4,9)/h1 >Q(".068")

    # At both witnesses, raw rank must fail and base-coordinate projection
    # must pass for every d>=16 in F_{d,d^2}, using analytic monotonicity.
    d=16
    for t in u,v:
        l,h=logs(t)
        assert l-(t-1)/2>0
        assert d*d*(l-(t-1)/2)-(t-1)*d-logs(Q(3))[1]>0
        # Difference d^2*(...)-(t-1)*d is then increasing for d>=16.
        assert 2*d*(l-(t-1)/2)>(t-1)
        ratio=t/(1+t)
        assert Q((d+1)**2,d**2)*ratio<1
        err=d*d*ratio**d/2
        assert d*((t-1)/2-logs((1+t)/2)[1])>err
    print("A",A,"C",C,"E",E)
    print("Two-point restricted bound > .43702; certified endpoint ~",
          float(Q(".43702")+slack(Q(".43702"))/(1+(C*u0+E*v0/2)/(2*h1))))
    print("At q=.410 some rank excess > .0545 log n; at q=.430 > .0141 log n")
    print("All d>=16 obstruction, projected rescue, and entropy fraction > .068 checked.")

def families(m):
    U=range(1<<m)
    for a in range(1,1<<len(U)):
        f=tuple(x for x in U if (a>>x)&1)
        if len(f)>1 and all((a>>(x|y))&1 for x,y in product(f,repeat=2)):
            yield f

def record_check(f,m,mode):
    n=len(f)
    rows={}
    for a,b in product(f,repeat=2):
        # An unmarked union record or an asymmetric marked record
        # whose extra bit tells whether the first arm contains bit zero.
        k=(a|b,(a&1) if mode else 0)
        c=rows.setdefault(k,[0,[0]*m,[0]*m,[0]*m])
        c[0]+=1
        for i in range(m):
            e=(a>>i)&1;g=(b>>i)&1
            c[1][i]+=e;c[2][i]+=g;c[3][i]+=e*g
    chk=0
    for i in range(m):
        z=Q(0);extra=Q(0)
        for k,(w,r,s,j) in rows.items():
            a,b,c=Q(r[i],w),Q(s[i],w),Q(j[i],w)
            W=Q(w,n*n)
            if (k[0]>>i)&1:assert a+b==1+c
            else:assert a==b==c==0
            # Independently sum four binary OR probabilities.
            mean=((2*a-a*a)+(a+b-a*b)+(b+a-b*a)+(2*b-b*b))/4
            z+=W*mean;extra+=W*c*(1-c)/4
        p=Q(sum((a>>i)&1 for a in f),n)
        assert z==p+p*(1-p)/2+extra
        chk+=1
    return chk

def check_families():
    n_pass=n_fail=n_total=n_inc=0
    for f in families(4):
        n_total+=1
        n_inc+=record_check(f,4,False)+record_check(f,4,True)
        hist=Counter(x.bit_count() for x in f)
        n=len(f);mu=Q(sum(x*c for x,c in hist.items()),n)
        passed=True
        for t in u,v:
            z=sum(c*t**x for x,c in hist.items())/n
            l,h=logs(z);w=(t-1)*mu
            if l>w:passed=False
            elif h>w:raise AssertionError("unclear interval")
        n_pass+=passed;n_fail+=not passed
    assert (n_total,n_inc)==(4943,39544)
    print(n_total,"nontrivial four-coordinate UC families;",
          n_inc,"exact all-arm coordinate checks over two record schemes;",
          n_pass,"pass /",n_fail,"fail the raw rank screen (not a universal theorem).")

if __name__=="__main__":
    constants()
    if "--full" in sys.argv:check_families()
