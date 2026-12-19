"""Author replay for Tanwei #448. Python 3, standard library, no inputs."""
from fractions import Fraction as F
from itertools import product
from math import lcm
from random import Random

def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))
def comp(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in comp(n-i,k-1):
                yield (i,)+tail

def prices(s,t):
    assert sum(s)==1 and t>0
    n=len(s); a=1-t; order=sorted(range(n),key=lambda i:s[i])
    u=[F(0)]*n
    for k,i in enumerate(order):
        past=order[:k]
        for b in range(k+1):
            J=past[:b]
            v=(t*s[i]-sum(s[j]*(u[j]+a) for j in J))/(1-sum(s[j] for j in J))
            if all(v-u[j]>=a for j in J) and all(v-u[j]<=a for j in past[b:]):
                u[i]=v
                break
        else: raise AssertionError("no recurrence cell")
    H=[[(u[i]-u[j]-a if u[i]-u[j]>a else F(0)) for j in range(n)] for i in range(n)]
    C=[[min(u[i],u[j]+a) for j in range(n)] for i in range(n)]
    assert all(F(0)<=v<=t for v in u)
    assert [u[i] for i in order]==sorted(u)
    assert all((u[i]>0)==(s[i]>0) for i in range(n))
    for i in range(n):
        assert u[i]==t*s[i]+dot(H[i],s) and dot(C[i],s)==t*s[i]
        assert dot(s,[max((int(y==i)+t*int(y==j)-u[y]) for y in range(n))
                       for j in range(n)])==1
    return u,H,C

def inverse(A,b):
    M=[list(x)+[y] for x,y in zip(A,b)]; n=len(M)
    for j in range(n):
        k=next(k for k in range(j,n) if M[k][j])
        M[j],M[k]=M[k],M[j]
        v=M[j][j]
        M[j]=[x/v for x in M[j]]
        for k in range(n):
            if k!=j:
                v=M[k][j]
                M[k]=[x-v*y for x,y in zip(M[k],M[j])]
    return [x[-1] for x in M]

def policy(s,t,u):
    n=len(s); a=1-t
    pick=[[j if u[i]-u[j]>a else i for j in range(n)] for i in range(n)]
    K=[[sum((s[k] for k in range(n) if pick[i][k]==j),F(0)) for j in range(n)] for i in range(n)]
    return pick,K

def induced(r,s,pick,t):
    n=len(r); pi=[F(0)]*n; v=F(0)
    for i,j in product(range(n),repeat=2):
        y=pick[i][j]; pi[y]+=r[i]*s[j]
        v+=r[i]*s[j]*(int(y==i)+t*int(y==j))
    return pi,v

def transport(r,s,pi,t):
    # Independent implementation: exact integer min-cost flow on the actual allocation problem.
    m=len(r); cells=[(i,j,r[i]*s[j]) for i,j in product(range(m),repeat=2) if r[i]*s[j]]
    D=lcm(*(v.denominator for i,j,v in cells),*(v.denominator for v in pi))
    N=2+len(cells)+m; sink=N-1; E=[[] for _ in range(N)]
    def edge(i,j,c,w):
        E[i].append([j,c,w,len(E[j])])
        E[j].append([i,0,-w,len(E[i])-1])
    for k,(i,j,v) in enumerate(cells,1):
        cap=int(v*D); edge(0,k,cap,0)
        for y in range(m):
            edge(k,1+len(cells)+y,cap,-(t.denominator*int(y==i)+t.numerator*int(y==j)))
    for y,p in enumerate(pi): edge(1+len(cells)+y,sink,int(p*D),0)
    sent=cost=0
    while sent<D:
        dist=[None]*N; dist[0]=0; pre=[None]*N
        for _ in range(N-1):
            change=False
            for i in range(N):
                if dist[i] is None: continue
                for k,(j,c,w,rev) in enumerate(E[i]):
                    if c and (dist[j] is None or dist[j]>dist[i]+w):
                        dist[j]=dist[i]+w; pre[j]=(i,k); change=True
            if not change: break
        assert dist[sink] is not None
        j=sink; flow=D-sent; chain=[]
        while j:
            i,k=pre[j]; chain.append((i,k))
            flow=min(flow,E[i][k][1]); j=i
            assert len(chain)<N
        for i,k in chain:
            j,c,w,h=E[i][k]; E[i][k][1]-=flow; E[j][h][1]+=flow
        sent+=flow; cost+=flow*dist[sink]
    return F(-cost,D*t.denominator)

def stationarity(s,t):
    u,H,C=prices(s,t); I=[i for i,x in enumerate(s) if x]
    T=[[H[i][j]+t*int(i==j) for j in I] for i in I]
    q=inverse(list(zip(*T)),[F(1)]*len(I))
    assert min(q)>0 and dot(q,[u[i] for i in I])==1
    assert all(dot(q,[C[i][j] for i in I])==t*q[k] for k,j in enumerate(I))
    return u,T,I,q

def star_bracket(pi,t):
    a=1-t; alpha=pi[0]; beta=pi[1]
    lo=alpha*a/t; hi=max(lo,beta)
    def Z(v): return [max(F(0),(p-v)/(2*alpha)) for p in pi[1:]]
    def eq(v):
        z=Z(v)
        return alpha*dot(z,z)+alpha*a/t*(1+sum(z))**2-v
    for _ in range(70):
        mid=(lo+hi)/2
        if eq(mid)>0: lo=mid
        else: hi=mid
    def val(v):
        z=Z(v)
        return 1+t*alpha+alpha*t*dot(z,z)+alpha*a*sum(z)**2
    return val(hi),val(lo)

rng=Random(448)
def mass(m,positive):
    w=[rng.randrange(1 if positive else 0,10) for _ in range(m)]
    if not any(w): w[0]=1
    return [F(v,sum(w)) for v in w]
subcrit=0
for trial in range(240):
    m=2+trial%4; r=mass(m,False); s=mass(m,False); pi=mass(m,True)
    t=F(1+trial%20,20)
    u,_,_=prices(s,t); score=transport(r,s,pi,t)
    assert score<=1+dot(pi,u)
    P=sorted(pi,reverse=True)
    if t<=P[0]/sum(P[:2]):
        assert score<=1+t*P[0] and 1+dot(pi,u)<=1+t*P[0]
        subcrit+=1

pf=checks=0
for m,d in [(2,20),(3,12),(4,7)]:
    P=([F(1,m)]*m,[F(2**(m-1-i),2**m-1) for i in range(m)],
       [F(m-i,m*(m+1)//2) for i in range(m)])
    for t in [F(1,3),F(1,2),F(11,20),F(3,5),F(2,3),F(4,5),F(97,100),F(1)]:
        bounds=[star_bracket(p,t)[1] if m==2 or t<=F(2,3) else None for p in P]
        for v in comp(d,m):
            if list(v)!=sorted(v,reverse=True): continue
            s=[F(k,d) for k in v]
            u,T,I,q=stationarity(s,t); pf+=1
            for pi,b in zip(P,bounds):
                val=1+dot(pi,u)
                if b is not None:
                    assert val<=b; checks+=1
                if t<=pi[0]/(pi[0]+pi[1]):
                    assert val<=1+t*pi[0]

# Rational examples where stationarity and equality of the original allocation are exact.
sat=0
for trial in range(96):
    m=2+trial%4; s=mass(m,False); t=F(11+trial%10,20)
    u,T,I,q=stationarity(s,t); pick,K=policy(s,t,u)
    P=F(4,5) if len(I)<m else F(1)
    r=[F(0)]*m
    for i,v in zip(I,q): r[i]=P*v/sum(q)
    J=[i for i in range(m) if not s[i]]
    for i in J: r[i]=(1-P)/len(J)
    pi,score=induced(r,s,pick,t)
    assert min(pi)>0 and score==1+dot(pi,u)==transport(r,s,pi,t)
    # Same price system turns stationarity into a forward, entirely deterministic witness.
    H=[[(u[i]-u[j]-(1-t) if u[i]-u[j]>1-t else F(0)) for j in range(m)] for i in range(m)]
    assert len(set(dot(r,[H[i][j]+t*int(i==j) for i in range(m)]) for j in I))==1
    sat+=1

# Genuine active kink is bad: one direction improves, other is flat here.
t=F(3,4); pi=[F(1,2)]*2; s=[F(2,3),F(1,3)]
u,_,_=prices(s,t); assert u[0]-u[1]==1-t
for e in [F(1,9),F(1,99),F(1,999)]:
    assert dot(pi,prices([s[0]+e,s[1]-e],t)[0])>dot(pi,u)
    assert dot(pi,prices([s[0]-e,s[1]+e],t)[0])==dot(pi,u)

# Finite positive-reward counterexample to the single-hub mechanism.
t=F(97,100); a=1-t; pi=[F(1,3)]*3
s=[F(3,5),F(7,30),F(1,6)]; r=[F(5,9),F(11,45),F(1,5)]
u,H,C=prices(s,t); pick,K=policy(s,t,u)
p,score=induced(r,s,pick,t)
assert pick==[[0,1,2],[1,1,2],[2,2,2]]
assert pi==p and score==1+dot(pi,u)==F(189419,135000)
A=t/2; B=(a+t/2)/3
diff=1+t/3+A+B-score
assert diff>0 and 4*A*B-diff**2==F(4082339,18225000000)>0
assert score>star_bracket(pi,t)[1]
print("PASS: 240 exact min-cost allocations, including",subcrit,"subcritical;")
print(pf,"exact price/spectral checks;",checks,"closed-star upper-grid checks;")
print(sat,"exact calibrated stationary witnesses; 3 active-kink perturbations;")
print("1 two-hub strict counterexample:",score)
