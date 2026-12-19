from fractions import Fraction as Q
from itertools import product
from math import prod
def redu(x):
    t=(x-1)/(x+1);u=t*t;p=t;y=Q(0)
    for i in range(40):
        y+=2*p/(2*i+1);p*=u
    return y,y+2*p/(81*(1-u))
LN2=redu(Q(2))
def ln(x):
    x=Q(x)
    if x<1:
        a,b=ln(1/x);return -b,-a
    k=0
    while x>2:x/=2;k+=1
    a,b=redu(x)
    return a+k*LN2[0],b+k*LN2[1]
mu=LN2[0]-Q(1,2)
rho=Q(".000002"); p=Q(".4042");K=Q("1.389");A=Q(".889")
fixed=p*K/(K-rho)
C=p*A/(K-rho)
assert fixed==Q(2807169,6944990)
small=3*mu/4-Q(1,48)
large=mu*(1-Q(1,128**2))-Q(1,12*128)
print("finite constant",float(fixed),float(C),"entropy lower n>=2",float(small),"n>=128",float(large))
v0=fixed+C*small/ln(128)[1]
assert v0>Q(".4108")
for n,claim in [(5000,Q(".4100")),(10**6,Q(".4078")),(10**27,Q(".4050"))]:
    L=min(v0,fixed+C*large/ln(n)[1])
    assert L>claim
    print(f"n <= {n}: lower bound > {float(claim):.4f}, rigorous lower endpoint ~{float(L):.10f}.")

# Independently test integer majorization for all union-closed families on four ground elements.
def all_families(m):
    U=list(range(1<<m))
    for mask in range(1,1<<(1<<m)):
        f=tuple(u for u in U if mask>>u&1)
        if len(f)>1 and all((mask>>(x|y))&1 for x in f for y in f):
            yield f
def check_families():
    tested=chains=0
    for f in all_families(4):
        n=len(f);cnt={x:0 for x in f}
        for x,y in product(f,repeat=2):cnt[x|y]+=1
        # Numeric bitmask order is a linear extension of inclusion.
        for k in range(1,n):
            D=set(f[:k])
            leak=sum((x|y) not in D for x,y in product(D,repeat=2))
            assert leak==k*k-sum(cnt[x] for x in D)
        d=sorted(cnt.values(),reverse=True)
        s=0
        for k,v in enumerate(d,1):
            s+=v
            assert s>=n*n-(n-k)**2
        if d==list(range(2*n-1,0,-2)):
            assert all(x|y in (x,y) for x,y in product(f,repeat=2));chains+=1
        tested+=1
    print(tested,"union-closed families with n>1 on the four-element ground set,",chains,"chain equalities.")
if __name__=="__main__":check_families()
