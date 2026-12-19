"""Author replay for Tanwei #450. Python 3 standard library."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product
from math import comb, factorial, isqrt, exp, sqrt, pi, erfc
from random import Random

def poibin(p):
    a=[F(1)]
    for x in p:
        b=[F(0)]*(len(a)+1)
        for i,v in enumerate(a):
            b[i]+=v*(1-x); b[i+1]+=v*x
        a=b
    return a

def tail(cases,beta):
    left=beta; gross=0
    for w,q in sorted(cases,reverse=True):
        v=min(left,q)
        gross+=v*w; left-=v
        if left<=0: break
    assert left<=0
    return gross

def cases(P,b,r,center=0):
    return [(2*b*(k-center)+2*x,p*(r if x else 1-r))
            for k,p in enumerate(P) for x in (0,1)]

def best_r(P,b,beta):
    raw=sorted([(2*b*k+2*x,x,p) for k,p in enumerate(P) for x in (0,1)],reverse=True)
    r_can={F(0),F(1)}; A=B=F(0)
    for w,x,p in raw:
        if x: B+=p
        else: A+=p
        if A!=B:
            r=(beta-A)/(B-A)
            if 0<r<1: r_can.add(r)
    return max((tail(cases(P,b,r),beta)-r,r) for r in r_can)

def qmass(rng,m):
    y=[rng.randrange(1,10) for _ in range(m)]
    return [F(k,sum(y)) for k in y]

# Rigorous rational intervals for the one normal root.
def alt(t,n):
    w=sum((t(k) for k in range(2*n)),F(0))
    return w,w+t(2*n)

def atan_bounds(x):
    return alt(lambda k:(-1)**k*x**(2*k+1)/(2*k+1),50)

def sqrt_bounds(z,n=55):
    D=10**n
    lo=isqrt(z[0].numerator*D*D//z[0].denominator)
    hi=isqrt(z[1].numerator*D*D//z[1].denominator)+1
    return F(lo,D),F(hi,D)

L,H=atan_bounds(F(1,5)); l,h=atan_bounds(F(1,239))
rad=sqrt_bounds((2*(16*L-4*h),2*(16*H-4*l)))
norm=(1/rad[1],1/rad[0])
def phi_Q_bounds(x):
    expb=alt(lambda k:(-1)**k*(x*x/2)**k/factorial(k),37)
    I=alt(lambda k:(-1)**k*x**(2*k+1)/((2*k+1)*2**k*factorial(k)),37)
    ph=(norm[0]*expb[0],norm[1]*expb[1])
    Q=(F(1,2)-norm[1]*I[1],F(1,2)-norm[0]*I[0])
    return ph,Q

def normal_cert():
    xl=F('0.6120031809');xr=F('0.6120031811')
    LP,LQ=phi_Q_bounds(xl); RP,RQ=phi_Q_bounds(xr)
    assert LP[0]-2*xl*LQ[1]>0 and RP[1]-2*xr*RQ[0]<0
    kaplo=1/(2*xr*RP[1]); kaphi=1/(2*xl*LP[0])
    assert F('2.46966644272737')<kaplo<kaphi<F('2.46966644323217')
    return float(kaplo),float(kaphi)

def dec(f): return Decimal(f.numerator)/Decimal(f.denominator)
def poisson(lam,tol):
    p=(-lam).exp(); P=[p]
    for k in range(1,10000):
        p=p*lam/k; P.append(p)
        if k>lam+2 and p<tol:
            break
    # Omitted mass is bounded by p times a geometric series (here ratio<1).
    tailm=P[-1]*lam/(k+1-lam)
    assert tailm<tol*max(1,lam)
    return P

def replay():
    rng=Random(450)
    convex=0; sites=0; cap=0
    for i in range(280):
        n=1+i%8
        p=[F(rng.randrange(0,13),12) for _ in range(n)]
        b=F(1+i%12,12); beta=F(rng.randrange(1,9),18); r=F(rng.randrange(17),16)
        lam=sum(p); B=poibin([lam/n]*n); A=poibin(p)
        old=tail(cases(A,b,r),beta); new=tail(cases(B,b,r),beta)
        assert old<=new
        for D,w in [(A,old),(B,new)]:
            atoms=cases(D,b,r)
            assert min(beta*c+sum(q*max(F(0),v-c) for v,q in atoms)
                       for c,q in atoms)==w
            x=w-r-beta-b*lam
            g=1-2*beta
            if b<=g or (lam>0 and g*g*lam>=4*beta*(1-beta)):
                assert x<=0;cap+=1
        if i%3==0:
            high,rr=best_r(B,b,beta); low,_=best_r(A,b,beta)
            assert high>=low
            assert all(high>=tail(cases(B,b,F(j,17)),beta)-F(j,17) for j in range(18))
            sites+=1
        convex+=1

    # Multiclass dominance, independent finite probability enumerations.
    mc=0
    for h in range(180):
        m=2+h%3; n=1+h%3
        rows=[qmass(rng,m) for _ in range(n+1)]
        Y=[F(0)]*m; correct=[F(0)]*(n+1)
        for zs in product(range(m),repeat=n+1):
            q=F(1)
            for row,z in zip(rows,zs): q*=row[z]
            y=(sum((i+1)*z for i,z in enumerate(zs))+h)%m if (sum(zs)+h)%4==0 else zs[0]
            Y[y]+=q
            for i,z in enumerate(zs): correct[i]+=q*int(y==z)
        top,nexttop=sorted(Y,reverse=True)[:2]; gap=top-nexttop
        for k in [1,2,3]:
            ws=[gap*F(1+(j+h)%k,k) for j in range(n)]
            assert correct[0]-1+sum(w*(c-top) for w,c in zip(ws,correct[1:]))<=0
        mc+=1

    # Explicit only-two-weak synergy, against single-weak threshold alpha=.51.
    beta=F(49,100); b=F(2,5); r=F(15,32); p=F(1,5)
    hit=[F(0)]*3; prior=F(0)
    for x,z,w in product((0,1),repeat=3):
        q=(r if x else 1-r)*(p if z else 1-p)*(p if w else 1-p)
        y=int(bool(x or (z and w)))
        prior+=q*y
        for i,a in enumerate((x,z,w)): hit[i]+=q*int(a==y)
    ex=hit[0]-1+b*(hit[1]+hit[2]-2*(1-beta))
    assert prior==beta and ex==F(11,4000)>0 and b<1-beta
    g,r_opt=best_r(poibin([p,p]),b,beta)
    assert g-beta-2*b*p==ex and r_opt==r

    approx=0
    with localcontext() as ctx:
        ctx.prec=55
        for lamq in [F(1,12),F(1,2),F(9,10),F(2),F(9,2)]:
            lam=dec(lamq); P=poisson(lam,Decimal('1e-48'))
            for n in [9,20,60]:
                Q=[dec(comb(n,k)*(lamq/n)**k*(1-lamq/n)**(n-k)) for k in range(n+1)]
                Q[0]+=1-sum(Q)
                for bq in [F(1,7),F(1,3),F(2,3)]:
                    b=dec(bq); r=Decimal('0.47'); be=Decimal('0.42')
                    v=tail(cases(P,b,r),be); w=tail(cases(Q,b,r),be)
                    assert abs(v-w)<=2*b*lam*lam/n+Decimal('1e-45')
                    assert v+Decimal('1e-45')>=w
                    approx+=1

    # Continuum critical-count check from the analytic elimination formula.
    def G(s):
        return s*exp(-1/(2*s*s))/sqrt(2*pi)-erfc(1/(s*sqrt(2)))/2 if s else 0
    tau_checks=0
    for k in [2.48,2.5,3,4,6,10]:
        cand=[]
        for j in range(1,4500):
            s=j/1000; e=G(s); D=s*s/(4*k*k)
            x=min(2,e/(k*D))
            if x>1: cand.append((D*x*x/(x-1),s))
        tau,sig=min(cand)
        for mult in [.9,1.1]:
            T=tau*mult
            N=10000
            vals=[(G(2*k*sqrt(l*(1-l/T)))-k*l) for l in (min(1,T)*i/N for i in range(1,N+1))]
            # These are grid checks, not a certified optimization in tau.
            assert (max(vals)>0)==(mult>1); tau_checks+=1

    print("PASS:",convex,"exact convex-order/transport pairs;",sites,"exact first-bias breakpoint checks;")
    print(cap,"exact zero-gain cutoffs;",mc,"multiclass rational checks;",approx,"Poisson/binomial bounds;")
    print(tau_checks,"normal profile grid controls; exact two-weak gain:",ex)
    print("rigorous normal-root bracket for kappa*:",normal_cert())

if __name__=="__main__":
    replay()
