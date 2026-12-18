#!/usr/bin/env python3
"""#397, exact probability, log-rational signs, no optional dependencies."""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from math import prod, lcm

class L:
    """A rational linear combination of logarithms of primes."""
    def __init__(self,d=()):
        self.d={p:F(x) for p,x in dict(d).items() if x}
    def __add__(self,other):
        a=self.d.copy()
        for p,x in other.d.items(): a[p]=a.get(p,0)+x
        return L(a)
    def __sub__(self,other):
        return self+other*(-1)
    def __mul__(self,c):
        return L({p:x*c for p,x in self.d.items()})
    def sign(self):
        m=lcm(*(x.denominator for x in self.d.values()))
        n,d=1,1
        for p,x in self.d.items():
            k=int(m*x)
            if k>0:n*=p**k
            else:d*=p**(-k)
        return (n>d)-(n<d)
    def __eq__(self,other):
        return self.d==other.d
def logq(a):
    a=F(a)
    def fac(n):
        z={};p=2
        while p*p<=n:
            while n%p==0:
                z[p]=z.get(p,0)+1;n//=p
            p+=1
        if n>1:z[n]=z.get(n,0)+1
        return L(z)
    return fac(a.numerator)-fac(a.denominator)
def suml(xs):
    t=L()
    for x in xs:t+=x
    return t
def entropy(probs):
    return suml(logq(a)*(-a) for a in probs if a)

def active_relation(P,z):
    """P given as its N rows; choose a fixed word z of the apex marginal type."""
    N=len(z);q=len(P[0])-1
    dom=tuple(product((0,1),repeat=N))
    doms=[tuple(w for w in dom if Counter(zip(w,z))==Counter((x[i],x[-1]) for x in P))
          for i in range(q)]
    R={e for e in product(*doms) if Counter(zip(*e,z))==Counter(P)}
    return doms,R

def paths(A,R,phase,n):
    q=len(A)
    def edge(ws,ast):
        return tuple(ws[(i-ast)%q] for i in range(q))
    def gen(prefix):
        j=len(prefix)
        if j==n:
            wrap=prefix+prefix[:q-1]
            yield prefix, all(edge(wrap[i:i+q],phase+i) in R for i in range(n-q+1,n))
            return
        for w in A[(phase+j)%q]:
            p=prefix+(w,)
            if j<q-1 or edge(p[-q:],phase+j-q+1) in R:yield from gen(p)
    return list(gen(()))

def phase_check(P,z,l,symmetric):
    A,R=active_relation(P,z)
    q=len(A);n=q*l
    base=L(); samples=0; each=[]
    for ph in range(q):
        W=paths(A,R,ph,n)
        cyc=[x for x,g in W if g]
        assert cyc
        samples+=len(cyc)
        res=logq(F(len(W),len(cyc)))
        if ph==0:base=res
        else:assert base==res
        costs=[]
        for m in range(q-1,n+1):
            C=Counter(x[:m] for x in cyc)
            # Open reference is uniform on extendible valid open prefixes.
            Op={x[:m] for x,_ in W}
            assert set(C)<=Op
            costs.append(logq(len(Op))-entropy([F(c,len(cyc)) for c in C.values()]))
        assert costs[0]==L() and costs[-1]==res
        delta=[b-a for a,b in zip(costs,costs[1:])]
        each.append(delta)
        # Finite version of C(h)=c+(h-1)q a for symmetric or q=2.
        qb=len({x[:q] for x,_ in W})
        fb=len({x[:q-1] for x,_ in W})
        tau=F(qb,fb)
        assert F(qb)*tau**(n-q)==len(W)
    avg=[suml(a[j] for a in each)*F(1,q) for j in range(n-q+1)]
    assert all((b-a).sign()>=0 for a,b in zip(avg,avg[1:]))
    port=suml(each[0][:q+1])
    if symmetric or q==2:
        assert all(suml(a[:q+1])==port for a in each)
        assert (base*F(q+1,n-q+1)-port).sign()>=0
    return samples,base,port

P2=((0,0,0),(1,0,0),(1,0,0),(1,1,0))
r1=phase_check(P2,(0,)*4,3,False)
P3=((0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0))
r2=phase_check(P3,(0,)*4,3,True)
P4=tuple((0,0,0,0,0) if i==4 else tuple(int(j==i) for j in range(4))+(0,)
         for i in range(5))
r3=phase_check(P4,(0,)*5,3,True)
assert any(x[1].sign()>0 and x[2].sign()>0 for x in (r1,r2,r3))

# Exact conditional-copy check, with nonconstant apex word.
P=((0,0,0),(1,1,0),(0,0,1))
q=2;l=3;n=q*l
zd=tuple(z for z in product((0,1),repeat=3) if sum(z)==1)
J=defaultdict(F)
for z in zd:
    A,R=active_relation(P,z)
    C=[x for x,g in paths(A,R,0,n) if g]
    for x in C:J[x,z]+=F(1,len(zd)*len(C))
Jcore=defaultdict(F); Jports=[defaultdict(F) for _ in range(l)]
def port(x,i):return tuple(x[(i*q+j)%n] for j in range(2*q))
for (x,z),p in J.items():
    Jcore[x]+=p
    for i,Jp in enumerate(Jports):Jp[port(x,i),z]+=p
copies=defaultdict(F)
for x,p in Jcore.items():
    zprobs=[]
    for i,Jp in enumerate(Jports):
        k=[Jp[port(x,i),z] for z in zd]
        zprobs.append([v/sum(k) for v in k])
    for ii in product(range(len(zd)),repeat=l):
        f=p*prod(zprobs[i][j] for i,j in enumerate(ii))
        if not f:continue
        zs=tuple(zd[j] for j in ii)
        copies[x,zs]+=f
        for i,z in enumerate(zs):
            a,b,c,d=port(x,i)
            assert all(Counter(zip(*e,z))==Counter(P) for e in ((a,b),(c,b),(c,d)))
assert sum(copies.values())==1
HZ=logq(len(zd))
HX=entropy(Jcore.values())
Iall=HX+HZ-entropy(J.values())
Iloc=[]
for jp in Jports:
    mp=defaultdict(F)
    for (x,z),m in jp.items():mp[x]+=m
    Iloc.append(entropy(mp.values())+HZ-entropy(jp.values()))
assert all((Iall-v).sign()>=0 for v in Iloc)
assert entropy(copies.values())==HX+HZ*l-suml(Iloc)

def bound(r,l):
    B=F(2*l)
    for q in range(2,r):
        den=q*(l-1)+1
        B=B*(1+F((l-1)*(q+1),den))+F(q*(q-2)*(l-1)*(l-2),(q-1)*den)
    return B
assert bound(3,3)==F(66,5) and bound(3,5)==F(70,3)
assert bound(4,3)==F(201,7) and bound(4,5)==F(2084,39)
assert bound(3,2)==8
for l in range(2,150):
    assert bound(3,l)==5*l-3+F(3*(l-1),2*l-1)
    assert bound(3,l)<7*l
    coeff=F(2)
    for r in range(3,17):
        q=r-1
        coeff=(2+F(1,q))*coeff+F(q-2,q-1)
        assert r*l<=bound(r,l)<=coeff*l
print("exact closed-word samples:",r1[0],r2[0],r3[0],"conditional-copy support:",len(copies))
print("all KL identities and signs exact in rational linear combinations of ln(prime)")
print("B3(3), B3(5), B4(3), B4(5):",*(bound(r,l) for r,l in ((3,3),(3,5),(4,3),(4,5))))
