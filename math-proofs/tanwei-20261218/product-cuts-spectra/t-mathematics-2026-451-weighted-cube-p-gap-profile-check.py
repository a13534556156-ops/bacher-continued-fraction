"""Author replay for Tanwei #451. Python 3 standard library."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product, permutations
from random import Random

def peval(a,x): return sum((v*x**k for k,v in enumerate(a)),F(0))
def mul(a,b):
    w=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): w[i+j]+=x*y
    return w
def power(a,k):
    z=[F(1)]
    for _ in range(k): z=mul(z,a)
    return z
def moment(a,m): return sum((v*m[k] for k,v in enumerate(a)),F(0))
def gauss(d):
    m=[F(1),F(0)]
    for j in range(2,d+1): m.append((j-1)*m[j-2])
    return m

def new_sign(M,a):
    return [sum(comb(k,j)*M[j]*a**(k-j) for j in range(k+1) if (k-j)%2==0)
            for k in range(len(M))]
def old_sign(M,a):
    A=[]
    for k,z in enumerate(M):
        A.append(z-sum(comb(k,j)*A[j]*a**(k-j) for j in range(k) if (k-j)%2==0))
    assert new_sign(A,a)==M
    return A
def sign_moments(weights,d=12):
    M=[F(1)]+[F(0)]*d
    for a in weights: M=new_sign(M,a)
    return M

def trial(weights,delta):
    # f(S)=S*(1-3 delta)+delta*S^3/A, S=sum a_i X_i, A=sum a_i^2.
    # u_i=a_i^2/A and p=4, so normalized energy uses multiplier A/a_i^2.
    A=sum(a*a for a in weights)
    geom=sign_moments(weights)
    h=[F(0),1-3*delta,F(0),delta/A]
    V=moment(power(h,4),geom)
    E=F(0)
    for a in set(weights):
        left=old_sign(geom,a)
        # Unsigned D_i f = a[1-3 delta+delta*a^2/A+3 delta * S_{-i}^2/A].
        slope=[1-3*delta+delta*a*a/A,F(0),3*delta/A]
        E+=weights.count(a)*A*a*a*moment(power(slope,4),left)
    return E,V,h

def full_trial(weights,h):
    A=sum(a*a for a in weights)
    E=V=F(0)
    for x in product((-1,1),repeat=len(weights)):
        L=sum(a*z for a,z in zip(weights,x)); v=peval(h,L)
        V+=v**4
        E+=sum(A/(a*a)*((v-peval(h,L-2*a*z))/2)**4 for a,z in zip(weights,x))
    return E/2**len(weights),V/2**len(weights)

def gaussian_trial(d):
    H=[F(0),1-3*d,F(0),d]
    Hp=[k*H[k] for k in range(1,len(H))]
    return moment(power(Hp,4),gauss(12)),moment(power(H,4),gauss(12)),moment(power(H,2),gauss(12))

def replay():
    rng=Random(451)
    a=F(1,20); N,V,V2=gaussian_trial(a)
    assert N/V<F(1,3)
    weights_test=0
    for k in range(1,9):
        for s in range(6):
            weights=[F(rng.randrange(1,8),rng.randrange(1,6)) for _ in range(k)]
            E,Vf,h=trial(weights,a)
            assert full_trial(weights,h)==(E,Vf)
            weights_test+=1
    uniform=0; prev=None
    for n in (1,2,3,4,8,16,32,64,128,256,512,1024,2048):
        w=[F(1)]*n; E,W,h=trial(w,F(0))
        assert E/W==F(n,3*n-2)
        E,W,h=trial(w,a)
        if n>=16:
            assert E/W<F(1,3), (n,E/W)
            if prev is not None: assert E/W<prev
            prev=E/W
        uniform+=1
    assert abs(prev-N/V)<F(1,2000)
    # Simultaneous monotone transport versus all permutations, not a floating solve.
    match=0
    for n in range(2,7):
        for i in range(27):
            x=[F(rng.randrange(-8,9),7) for _ in range(n)]
            y=[F(rng.randrange(-6,7),5) for _ in range(n)]
            xs,ys=sorted(x),sorted(y)
            score=sum((v-w)**4 for v,w in zip(xs,ys))
            best=min(sum((v-w)**4 for v,w in zip(xs,z)) for z in permutations(y))
            assert score==best
            match+=1
    # One Rademacher macro axis plus Gaussian diffuse remainder: exact polynomial control.
    u=F(1,3); d=1-u; e=F(1,8)
    hybrid=(N/d+e**4/u)/(V+6*e**2*V2+e**4)
    assert hybrid<min(1/u,(N/V)/d)
    # Confirm arbitrary capped profiles obey the weighted Euclidean Holder inequality for p=4;
    # demonstrate exact saturation on derivatives proportional to sqrt(u).
    hold=0
    for n in range(1,13):
        for _ in range(20):
            z=[F(rng.randrange(1,9),10) for _ in range(n)]
            S=sum(v*v for v in z); u=[v*v/S for v in z]
            g=[F(rng.randrange(-7,8),6) for _ in range(n)]
            assert sum(x*x for x in g)**2<=sum(x**4/v for x,v in zip(g,u))
            assert sum(x*x for x in z)**2==sum(x**4/v for x,v in zip(z,u))
            hold+=1
    print("PASS:",weights_test,"exact full-cube vs moment comparisons;",uniform,"uniform dimensions through 2048;")
    print(match,"exhaustive monotone-transport comparisons;",hold,"weighted Holder checks;")
    print("p=4 Gaussian polynomial ratio:",N/V,"(linear 1/3); mixed test:",hybrid)
if __name__=="__main__":
    replay()
