#!/usr/bin/env python3
"""Author replay #471: exact scalar reductions of full fixed-n multinomial MLEs."""
from decimal import Decimal as D, getcontext
from math import exp, factorial
getcontext().prec=77
Z,O,TWO=D(0),D(1),D(2)
p=D('.35'); l1=D('1.4'); l2=D('.85'); omega=D('1.2'); beta=D('1.25')
K=l1*l2*omega


def bisect(lo,hi,f):
    assert f(lo)<=0<=f(hi)
    for _ in range(320):
        v=(lo+hi)/2
        if f(v)<0:
            lo=v
        else:
            hi=v
    return (lo+hi)/2


def q_leading(n,m1,m2):
    rhs=K*(-beta*n.ln()).exp()
    if m1 and m2:
        return rhs/(m1*m2)
    if m1 or m2:
        return (rhs/max(m1,m2)).sqrt()
    return (rhs.ln()/3).exp()


def poisson(n,m1,m2):
    rhs=K*(-beta*n.ln()).exp()
    q=bisect(Z,max(O,rhs),lambda q:q*(m1+q)*(m2+q)-rhs)
    return q, ((m1+q)/l1).ln(), ((m2+q)/l2).ln()


def exact(n,bulk,m1,m2):
    # Types: (0,0,0),(1,0,0),(2,1,0),(-1,0,1),(3,-1,-1).
    # Empirical third rare count is zero.
    tiny=omega*(-beta*n.ln()).exp()
    p0=1-p-(l1+l2+tiny)/n
    rhs=K*(-beta*n.ln()).exp()*p0/(p**4*n**3)
    def eq(q):
        Y0=n-bulk-m1-m2+q
        Y1=bulk-4*q
        return q*(m1+q)*(m2+q)-rhs*Y1**4/Y0
    q=bisect(Z,min(O,bulk/4),eq)
    Y0=n-bulk-m1-m2+q; Y1=bulk-4*q
    u=(Y1*p0/(Y0*p)).ln()
    nor=n*p0/Y0
    x=((m1+q)*nor/l1).ln()-2*u
    y=((m2+q)*nor/l2).ln()+u
    odds=[p0,p*u.exp(),l1/n*(2*u+x).exp(),l2/n*(-u+y).exp(),tiny/n*(3*u-x-y).exp()]
    X=[n*v/sum(odds) for v in odds]
    theo=[Y0,Y1,m1+q,m2+q,q]
    assert max(abs(a/b-1) for a,b in zip(X,theo))<D('1e-68')
    assert abs(X[1]+2*X[2]-X[3]+3*X[4]-(bulk+2*m1-m2))<D('1e-60')
    return q,u,x,y


def lead_shift(m1,m2):
    if not m1 and not m2:
        return -TWO/3,D(7)/3
    if not m1:
        return -p/2,1+p
    if not m2:
        return p-2,3-p/2
    return p-2,1+p


def replay():
    s_cnt=0
    for m1,m2 in ((0,0),(0,3),(2,0),(1,2),(5,4)):
        end=[]
        for n1 in (200,1000,5000,25000,125000,625000,3125000,15625000,78125000):
            n=D(n1)
            Q,xp,yp=poisson(n,m1,m2)
            q0=q_leading(n,m1,m2)
            for zz in (D('-.72'),D('.83')):
                bulk=(p*n+zz*n.sqrt()).to_integral_value()
                q, u, x, y=exact(n,bulk,m1,m2)
                ax,ay=lead_shift(m1,m2)
                er1=abs(q/q0-1)
                eu=abs(n.sqrt()*u-(bulk-p*n)/(n.sqrt()*p*(1-p)))
                er2=max(abs(n.sqrt()*(x-xp)-ax*n.sqrt()*u),
                        abs(n.sqrt()*(y-yp)-ay*n.sqrt()*u))
                assert abs(q/Q-1)<D('2')
                if not m1 and not m2:
                    assert abs(x-xp-ax*u)<D('1e-65')
                    assert abs(y-yp-ay*u)<D('1e-65')
                s_cnt+=1
            end.append((float(er1),float(eu),float(er2)))
        assert max(end[-1])<.002,(m1,m2,end)
        assert all(end[-1][i]<end[0][i]/20+1e-13 for i in range(3)),(m1,m2,end)
        print("critical pattern",m1,m2,"final intensity / Gaussian score / transfer error",
              *[f"{a:.3e}" for a in end[-1]])
    print("joint, conditional three-dimensional MLE checks:",s_cnt)


def occurrence():
    p1,p2=float(l1),float(l2)
    folds=((0,0),(0,1),(1,0),(1,1))
    def shot(n,L):
        return exp(n*__import__("math").log1p(-L/n))
    checks=0
    for n in (64,256,1024,4096,16384,65536,262144):
        arr=[shot(n,p1+p2),shot(n,p1)-shot(n,p1+p2),
             shot(n,p2)-shot(n,p1+p2),1-shot(n,p1)-shot(n,p2)+shot(n,p1+p2)]
        truth=[(exp(-p1) if a==0 else 1-exp(-p1))*
               (exp(-p2) if b==0 else 1-exp(-p2)) for a,b in folds]
        for x,y in zip(arr,truth):
            assert abs(x-y)<3/n
            checks+=1
    prob=[(exp(-p1) if a==0 else 1-exp(-p1))*
          (exp(-p2) if b==0 else 1-exp(-p2)) for a,b in folds]
    print("fixed-size multinomial pattern probability checks:",checks)
    print("escape direction probabilities (both, first only, second only, neither):",
          [round(x,12) for x in prob])


if __name__=="__main__":
    replay()
    occurrence()
    print("OK: author replay only; not independent/formal verification.")
