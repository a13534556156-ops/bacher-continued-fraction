"""TV #333: exact mixed 1/2-twin spectral Frankl-completeness controls."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations,product
from math import gcd,lcm

def adj(n,E):
    L=[set() for _ in range(n)]
    for i,j in E:
        assert 0<=i<j<n
        L[i].add(j);L[j].add(i)
    return L
def conn(L):
    T={0};U=[0]
    while U:
        i=U.pop()
        for j in L[i]-T:T.add(j);U.append(j)
    return len(T)==len(L)
def Mmat(L,s):
    return [[Q((2**s[i]-1) if i==j else -int(j in L[i]))
             for j in range(len(L))] for i in range(len(L))]
def pd(M):
    R=[a.copy() for a in M]
    for i in range(len(R)):
        if R[i][i]<=0:return False
        for u in range(i+1,len(R)):
            for v in range(i+1,len(R)):
                R[u][v]-=R[u][i]*R[i][v]/R[i][i]
    return True
def rref(M,b=None):
    R=[a.copy()+([] if b is None else [b[i]]) for i,a in enumerate(M)]
    k=0;P=[]
    for j in range(len(M)):
        t=next((t for t in range(k,len(M)) if R[t][j]),None)
        if t is None:continue
        R[k],R[t]=R[t],R[k]
        u=R[k][j];R[k]=[x/u for x in R[k]]
        for i in range(len(M)):
            if i!=k and R[i][j]:
                u=R[i][j];R[i]=[x-u*y for x,y in zip(R[i],R[k])]
        P.append(j);k+=1
    return R,P
def solve(M,b):
    R,P=rref(M,b);assert len(P)==len(M)
    return [R[j][-1] for j in P]
def positive_witness(M,L,s):
    R,P=rref(M)
    z=None
    if len(P)==len(L)-1:
        (k,)=set(range(len(L)))-set(P)
        n=[Q(0)]*len(L);n[k]=Q(1)
        for i,j in enumerate(P):n[j]=-R[i][k]
        if all(x>0 for x in n):z=n
    if z is None:
        z=[Q(1)]*len(L)
        for _ in range(1000):
            u=[sum(z[j] for j in J)/(2**s[i]-1) for i,J in enumerate(L)]
            if all(a>=b for a,b in zip(u,z)):break
            z=[a+b for a,b in zip(z,u)]
            Z=sum(z);z=[a/Z for a in z]
        else:raise AssertionError("positive witness not found")
    assert all(sum(z[j] for j in J)>=(2**s[i]-1)*z[i] for i,J in enumerate(L))
    return z
def check_positive(L,s,z):
    w=[Q(2**k-1,k)*x for k,x in zip(s,z)]
    a={(i,j):w[i]*z[j]/sum(z[k] for k in L[i]) for i,J in enumerate(L) for j in J}
    for i,J in enumerate(L):
        assert sum(a[i,j] for j in J)==w[i]
        assert all(a[i,j]<=Q(s[j],s[i]*(2**s[j]-1))*w[j] for j in J)
        J=sorted(J)
        if len(J)<=4:  # finite local rows; larger degree follows their coefficient bounds
            for v in product(*(range(s[j]+1) for j in J)):
                credit=sum(m*w[j] for m,j in zip(v,J))
                for t in range(s[i]):
                    assert sum((2**(t+m)-1)*a[i,j] for m,j in zip(v,J))<=t*w[i]+credit
                if s[i]==2:
                    assert sum(2*2**m*a[i,j] for m,j in zip(v,J))<=2*w[i]+credit
        else:
            for j in J:
                for m in range(s[j]+1):
                    assert s[i]*(2**m-1)*a[i,j]<=m*w[j]
    for i,J in enumerate(L):
        for j in J:
            if i>=j:continue
            for u in range(1,s[i]+1):
                for v in range(1,s[j]+1):
                    for b in range(1,u+1):
                        for c in range(1,v+1):
                            assert 2**(u+v-b-c)*(b*a[i,j]+c*a[j,i])<=u*w[i]+v*w[j]

def check_graph(n,E,s):
    L=adj(n,E);assert conn(L)
    M=Mmat(L,s)
    if pd(M):
        z=solve(M,[Q(1)]*n);assert all(i>0 for i in z)
        assert all(sum(z[j] for j in J)/(2**s[i]-1)-z[i]==-Q(1,2**s[i]-1) for i,J in enumerate(L))
        return False
    else:
        check_positive(L,s,positive_witness(M,L,s));return True

def popmask(s):
    b=0;B=[]
    for d in s:B.append(((1<<d)-1)<<b);b+=d
    return B,b
def balances(F,N):
    return tuple(2*sum(x>>b&1 for x in F)-len(F) for b in range(N))
def exact_negative(n,E,s):
    L=adj(n,E);B,N=popmask(s);G={B[i]|B[j] for i,j in E}
    f=[]
    for i,Ki in enumerate(B):
        bad=2**(N-s[i]-sum(s[j] for j in L[i]))*prod0(2**s[j]-1 for j in L[i])
        F={X for X in range(1<<N) if not(X&Ki) or X&Ki==Ki and any(X&B[j]==B[j] for j in L[i])}
        assert G<=F and all(x|y in F for x,y in product(F,repeat=2))
        bal=balances(F,N)
        for j,Kj in enumerate(B):
            u=-bad if i==j else Q(bad,2**s[j]-1) if j in L[i] else 0
            assert all(bal[k]==u for k in range(N) if (Kj>>k)&1)
        f.append((F,bad,bal))
    z=solve(Mmat(L,s),[Q(1)]*n)
    rat=[a/b for a,(_,b,_) in zip(z,f)]
    scale=lcm(*(x.denominator for x in rat))
    cnt=[int(x*scale) for x in rat]
    g=gcd(*cnt);cnt=[x//g for x in cnt]
    drift=[sum(o*c[2][j] for o,c in zip(cnt,f)) for j in range(N)]
    assert all(x<0 for x in drift)
    closure={0}
    for t in G:closure|={x|t for x in closure}
    b=balances(closure,N)
    repeat=max([1,*[1+x//(-y) for x,y in zip(b,drift) if x>=0]])
    bags=[F for (F,_,_),c in zip(f,cnt) for _ in range(c*repeat)]
    assert 2<=len(bags)<=9
    T=((1<<len(bags))-1)<<N
    ext=set(closure)
    for i,F in enumerate(bags):ext|={x|(T^(1<<(N+i))) for x in F}
    ext|={x|T for x in range(1<<N)}
    assert G<=ext and all(x|y in ext for x,y in product(ext,repeat=2))
    ba=balances(ext,N+len(bags))
    assert ba[:N]==tuple(x+repeat*y for x,y in zip(b,drift))
    assert all(x<0 for x in ba[:N]) and all(x>0 for x in ba[N:])
    print("tagged explicit",s,"rows",len(ext),"balances",ba,"tags",len(bags))

def prod0(S):
    x=1
    for z in S:x*=z
    return x

def abstract_check():
    counts=[0,0]
    for n in range(2,5):
        base=list(combinations(range(n),2))
        for m in range(1,1<<len(base)):
            E=[e for i,e in enumerate(base) if m>>i&1]
            if not conn(adj(n,E)):continue
            for s in product((1,2),repeat=n):
                counts[check_graph(n,E,s)]+=1
    print("connected labelled base n=2..4, mixed clone size: nonFC,FC",counts)
    for v in (8,9,10):
        E=[(0,i) for i in range(1,v+1)]
        assert check_graph(v+1,E,[2]*(v+1))==(v>=9)
    for v in (2,3,4):
        E=[(0,i) for i in range(1,v+1)]
        assert check_graph(v+1,E,[2]+[1]*v)==(v>=3)
        assert check_graph(v+1,E,[1]+[2]*v)==(v>=3)
    for n in (4,6,8,10,12):
        circle={tuple(sorted((i,(i+1)%n))) for i in range(n)}
        diam={(i,i+n//2) for i in range(n//2)}
        H=circle|diam;assert len(H)==3*n//2
        assert check_graph(n,sorted(H),[2]*n)
        g=(0,n//2);P=H-{g}
        assert not check_graph(n,sorted(P),[2]*n)
        P|={(0,n),(n//2,n)}
        assert len(P)==(3*(n+1)-1)//2 and not check_graph(n+1,sorted(P),[2]*(n+1))
    print("star thresholds, cubic equality, even deletion and odd subdivision extremals exact")
if __name__=="__main__":
    abstract_check()
    exact_negative(3,[(0,1),(0,2),(1,2)],[2,2,2])
    exact_negative(2,[(0,1)],[1,2])
