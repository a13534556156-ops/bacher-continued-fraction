"""Author replay for Tanwei #449. Standard Python 3, rational where indicated."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from random import Random
import sys

def price_sweep(t,p,d=F(0)):
    """Sorted break-point sweep, d is external mass at price 0."""
    a=1-t; old=[]; u=[]
    for w in sorted(p):
        # Start with x = t*w, then add one broken linear branch at a time.
        v=t*w; slope=F(1)
        for q,z in ([(d,F(0))] if d else [])+old:
            cut=z+a
            if v<=cut: break
            assert slope>q
            v=(slope*v-q*cut)/(slope-q)
            slope-=q
        old.append((w,v)); u.append(v)
    return u

def verify_prices(t,p,d,v):
    assert list(p)==sorted(p) and len(v)==len(p) and d+sum(p)==1
    a=1-t
    for i,x in enumerate(v):
        assert F(0)<=x<=t
        assert x==t*p[i]+d*max(F(0),x-a)+sum(y*max(F(0),x-z-a) for y,z in zip(p,v))

def comp(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in comp(n-i,k-1):
                yield (i,)+tail

def ceil(x): return -((-x.numerator)//x.denominator)
def dec(x): return Decimal(x.numerator)/Decimal(x.denominator)
def h(k):
    return sum((Decimal(j).sqrt()-Decimal(j-1).sqrt())**2 for j in range(1,k+1))

def replay():
    rng=Random(449); pairs=shifts=0
    for case in range(144):
        t=[F(11,20),F(3,5),F(2,3),F(7,10),F(3,4),F(4,5),F(9,10),F(19,20),F(97,100)][case%9]
        delta=(1-t)/t; K=ceil(1/delta)-1; k=1+case%min(K,6)
        y=[rng.randrange(1,50) for _ in range(k+1)]
        rem=(1-k*delta)/sum(y); p=sorted(delta+rem*v for v in y[:k]); d=rem*y[-1]
        v=price_sweep(t,p,d); verify_prices(t,p,d,v)
        for n in [ceil(1/delta)+2,ceil(1/delta)+19]:
            raw=[rng.randrange(1,4) for _ in range(n)]
            # Equal and unequal diffuse tails, with a guaranteed small maximum.
            w=[d/n]*n if n%2 else sorted(d*x/sum(raw) for x in raw)
            if max(w)>delta:
                w=[d/n]*n
            s=w+p; u=price_sweep(t,s); verify_prices(t,s,F(0),u)
            assert u[:n]==[t*x for x in w]
            bound=((1+1/delta)**k-1)*max(u[:n])
            assert max(abs(x-y) for x,y in zip(v,u[n:]))<=bound
            assert abs(t*d+sum(v)-sum(u))<=k*bound
            C=t*sum(x*x for x in w)/(1-d)
            if min(v)>1-t+C+max(u[:n]):
                assert u[n:]==[x-C for x in v]
                assert sum(u)==t*d+sum(v)-k*C
                shifts+=1
            pairs+=1

    # Independent direct outcome enumeration at exact rational one-hub optima.
    opt=0
    for m in range(2,31):
        n=m-1
        for s0 in [F(9,10),F(19,20),F(39,40)]:
            t=1/(s0*s0*(1+F(1,n))+1-F(1,n)); a=1-t
            assert F(1,2)<t<=F(2,3)
            A=t*(1+F(1,n)); B=a+t/n
            assert s0*s0==B/A
            q=(1-s0)/n; s=[q]*n+[s0]
            pi=F(1,m); r0=pi/s0; r=[pi-r0*q]*n+[r0]
            u=price_sweep(t,s); verify_prices(t,s,F(0),u)
            # X=hub can be overwritten by any second value; X elsewhere stays.
            P=[F(0)]*m; score=F(0); reward=[F(0),F(0)]
            for i in range(m):
                for j in range(m):
                    y=j if i==n else i
                    P[y]+=r[i]*s[j]
                    reward[0]+=r[i]*s[j]*int(y==i)
                    reward[1]+=r[i]*s[j]*int(y==j)
                    score+=r[i]*s[j]*(int(y==i)+t*int(y==j))
            assert P==[pi]*m and score==1+sum(u)/m
            assert m*(score-1)==t+A*(1-s0)**2
            assert max(u[:-1])<=2*t*t/((1-t)*(m-1))
            opt+=1

    # Test ordinary grid prices against the headline uniform bounds,
    # using finite h_k rather than merely comparing rounded logarithms.
    grid=0
    with localcontext() as ctx:
        ctx.prec=64
        H={j:h(j) for j in range(1,513)}
        eps=Decimal('1e-56')
        for t in [F(1,3),F(1,2),F(3,5),F(7,10),F(9,10),F(19,20),F(99,100),F(1)]:
            for m,D in [(2,30),(3,20),(4,14),(5,10)]:
                for z in comp(D,m):
                    if list(z)!=sorted(z): continue
                    s=[F(x,D) for x in z]; u=price_sweep(t,s)
                    assert dec(sum(u))<=H[m]+eps
                    if t<1:
                        k=sum(x>1-t for x in u)
                        ub=dec(t)+(dec(t)*H[k] if k else Decimal(0))
                        assert dec(sum(u))<=ub+eps
                    grid+=1
        crossover=0
        for m in [1,2,3,5,12,19,32,64,128,233,256,512]:
            for a in [F(0),F(1,2000),F(1,100),F(1,19),F(1,5),F(1,2),F(1)]:
                d=min(F(m),1/a) if a else F(m)
                k=int(d); lower=(1-dec(a)/2)*H[k]-dec(a)*k/2
                upper=min(H[m],Decimal(1)+H[k]) if a else H[m]
                assert lower+eps>=dec(d).ln()/4-(1+Decimal(2).ln())/4
                assert upper<=dec(d).ln()/4+Decimal(9)/4+eps
                crossover+=1

    # Exact continuum and finite two-hub control, directly calibrated.
    t=F(19,20); a=1-t; p1=F(1,12);p2=F(1,4);d=F(2,3)
    v=price_sweep(t,[p1,p2],d)
    assert v==[F(11,80),F(181,240)] and t*d+sum(v)==F(61,40)
    assert 1+t-F(61,40)>0 and 4*t*a-(1+t-F(61,40))**2==F(3,320)
    n=43; m=n+2; s=[d/n]*n+[p1,p2]
    r=[(1-F(4,n))/m]*n+[F(2,m),F(4,m)]
    P=[F(0)]*m; W=F(0)
    for i in range(m):
        for j in range(m):
            y=j if i==n+1 or (i==n and j<n) else i
            P[y]+=r[i]*s[j]
            W+=r[i]*s[j]*(int(y==i)+t*int(y==j))
    assert P==[F(1,m)]*m and m*(W-1)==F(61,40)-F(38,15*n)
    assert W==1+sum(price_sweep(t,s))/m
    A=t*(1+F(1,m-1));B=a+t/(m-1); dm=t+A+B-m*(W-1)
    assert dm>0 and 4*A*B-dm*dm==F(116431,292881600)
    # Threshold ghost removal and positive-dust perturbation, exact.
    t=F(4,5); a=1-t; d=F(1,4); p=[F(1,4),F(1,2)]
    v=price_sweep(t,p,d)
    assert v==[F(1,5),F(1,2)]
    d2=F(3,5); p2=[1-d2]
    assert price_sweep(t,p2,d2)==v[1:] and d2-d>p[0]
    assert t*d2+sum(v[1:])>t*d+sum(v)
    t=F(17,20); a=1-t; p=[F(1,4),F(3,4)]
    v=price_sweep(t,p)
    e=F(1,100); d=e/(a+e); p2=[(1-d)*x for x in p]
    assert price_sweep(t,p2,d)==[x-e for x in v]
    assert t*d>2*e
    print("PASS:",pairs,"exact diffuse-compression comparisons, including",shifts,"exact shift identities;")
    print("2 boundary perturbation checks (ghost merge and dust creation);")
    print(opt,"exact calibrated star optima;",grid,"finite price grids;",crossover,"log crossover checks;")
    print("one strict continuum and one 45-label two-hub witness:",F(61,40),m*(W-1))

if __name__=="__main__":
    if len(sys.argv)>1:
        t=F(sys.argv[1]); p=sorted(F(x) for x in sys.argv[2:]); d=1-sum(p)
        assert F(1,2)<t<1 and d>=0 and all(x>=(1-t)/t for x in p)
        v=price_sweep(t,p,d); verify_prices(t,p,d,v)
        print("prices:",v,"tail:",d,"certified lower for L(t):",t*d+sum(v))
    else:
        replay()
