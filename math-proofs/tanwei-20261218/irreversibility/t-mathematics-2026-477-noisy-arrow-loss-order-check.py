#!/usr/bin/env python3
"""#477: finite-block derivative and sparse reflection-excursion replay."""
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod

getcontext().prec = 165


def dec(x):
    return D(x.numerator)/D(x.denominator)


@lru_cache(None)
def lograt(x):
    return dec(x).ln()


def phi(a,b):
    if not a and not b:
        return D(0)
    assert a>0 and b>0
    return dec(a)*lograt(a/b)-dec(a)+dec(b)


def rev(P):
    # Every example here is doubly stochastic.
    assert all(sum(c)==1 for c in zip(*P))
    return tuple(zip(*P))


def block_p(A,pi,w):
    return pi[w[0]]*prod(A[i][j] for i,j in zip(w,w[1:]))


def block_derivative(A,pi,R,y):
    z=F(0)
    for k,b in enumerate(y):
        for j in range(len(A)):
            if R[j][b]!=int(j==b):
                z+=(R[j][b]-int(j==b))*block_p(A,pi,y[:k]+(j,)+y[k+1:])
    return z


def triples(P,Q,R,pi):
    n=len(P)
    inside,left,right=D(0),D(0),D(0)
    exact=True
    for i,b in product(range(n),repeat=2):
        for j in range(n):
            if j==b or not R[j][b]:
                continue
            s=R[j][b]
            left+=dec(pi[b]*P[b][i])*phi(s*pi[j]*P[j][i]/(pi[b]*P[b][i]),
                                          s*pi[j]*Q[j][i]/(pi[b]*Q[b][i]))
            right+=dec(pi[i]*P[i][b])*phi(s*P[i][j]/P[i][b],s*Q[i][j]/Q[i][b])
            for k in range(n):
                a=s*P[i][j]*P[j][k]/(P[i][b]*P[b][k])
                c=s*Q[i][j]*Q[j][k]/(Q[i][b]*Q[b][k])
                inside+=dec(pi[i]*P[i][b]*P[b][k])*phi(a,c)
                exact &= (a==c)
    return inside,left,right,exact


def verify_derivative(A,Q,R,pi,length):
    H=D(0)
    dsP=F(0)
    dsQ=F(0)
    for w in product(range(len(A)),repeat=length):
        p,q=block_p(A,pi,w),block_p(Q,pi,w)
        u,v=block_derivative(A,pi,R,w),block_derivative(Q,pi,R,w)
        dsP+=u
        dsQ+=v
        H+=dec(u)*lograt(p/q)-dec(p*v/q)
    assert dsP==dsQ==0
    return -H


def complete_controls():
    A=[[F(0)]*3 for _ in range(3)]
    for i in range(3):
        A[i][i]=A[i][(i-1)%3]=F(1,4)
        A[i][(i+1)%3]=F(1,2)
    pi=[F(1,3)]*3
    Q=rev(A)
    R=[[F(int(i==j)) for j in range(3)] for i in range(3)]
    R[0]=[F(0),F(1),F(0)]
    L,I,J,z=triples(A,Q,R,pi)
    assert L>0 and not z
    count=0
    for n in (2,3,4,5,6,7):
        H=verify_derivative(A,Q,R,pi,n)
        assert abs(H-((n-2)*L+I+J))<D('1e-155')
        count+=1

    # Four-state positive chain with a genuinely noisy but EP-neutral block.
    B=[[F(0)]*4 for _ in range(4)]
    for i,s in ((0,F(1,32)),(1,F(1,16))):
        B[i][2]=2*s
        B[2][i]=s
        B[3][i]=2*s
        B[i][3]=s
    B[2][3]=F(3,16)
    B[3][2]=F(3,32)
    B[0][1]=B[1][0]=F(1,16)
    for i in range(4):
        B[i][i]=1-sum(B[i])
    pi=[F(1,4)]*4
    Q=rev(B)
    R=[[F(int(i==j)) for j in range(4)] for i in range(4)]
    R[0]=[F(0),F(1),F(0),F(0)]
    R[1]=[F(1),F(0),F(0),F(0)]
    Z,I,J,z=triples(B,Q,R,pi)
    assert Z==0 and z
    for n in (2,3,4,5):
        H=verify_derivative(B,Q,R,pi,n)
        assert abs(H-((n-2)*Z+I+J))<D('1e-155')
        count+=1
    return L,count


def binary_loss(L, r, eps):
    a=dec(r)
    b=1-a
    logab=lograt(r/(1-r))
    out=D(0)
    for j in range(L+1):
        f=(1-eps)**(L-j)*eps**j
        g=(1-eps)**j*eps**(L-j)
        s=a*f+b*g
        t=b*f+a*g
        out+=comb(L,j)*((a*f-b*g)*logab-s*(s/t).ln())
    return out


def cross_lengths(m,p,last):
    cross=defaultdict(F)
    for u in (p,1-p):
        v=1-u
        b={1:u}
        for t in range(2,last+1):
            new=defaultdict(F)
            for i,w in b.items():
                if i+1==m:
                    cross[t]+=w*u
                else:
                    new[i+1]+=w*u
                if i>1:
                    new[i-1]+=w*v
            b=new
    return cross


def leading(m,p):
    q=1-p
    a=p**m/(p**m+q**m)
    b=1-a
    L=m-1
    k=(L+1)//2
    log=lograt(a/b)
    if L%2==0:
        coeff=D(comb(L,k))*dec(a-b)*log
    else:
        coeff=D(comb(L,k-1))*(dec((a-b)**2/(a*b))+2*dec(a-b)*log)
    return k,coeff*dec((p**m+q**m)/m)


def verify_sparse():
    tests=0
    p=F(2,3)
    for m in range(3,18):
        k,c=leading(m,p)
        assert k==m//2
        r=p**m/(p**m+(1-p)**m)
        d=cross_lengths(m,p,m+12)
        assert d[m]==p**m+(1-p)**m
        assert all(v==0 for t,v in d.items() if (t-m)%2)
        for eps in (D('1e-8'),D('1e-10'),D('1e-12')):
            short=dec(d[m]/m)*binary_loss(m-1,r,eps)
            part=sum(dec(w/m)*binary_loss(t-1,r,eps) for t,w in d.items() if w)
            assert abs(part/(c*eps**k)-1)<D(5000000)*eps
            assert abs(short/(c*eps**k)-1)<D(5000000)*eps
            # Longer excursions have no leading term. This is a truncated
            # independent check; the proof bounds the entire tail uniformly.
            assert abs(part-short)<D(20000)*c*eps**(k+1)
            tests+=1
    k,c4=leading(4,p)
    assert k==2 and abs(c4-(D(425)/192+D(5)/18*lograt(F(16))))<D('1e-160')
    k,c5=leading(5,p)
    assert k==2 and abs(c5-D(62)/405*lograt(F(32)))<D('1e-160')
    return tests,c4,c5


def main():
    L,count=complete_controls()
    tests,c4,c5=verify_sparse()
    print('complete support: finite-block derivative checks',count,'; positive example',
          format(L,'.13g'),'; neutral confusion component coefficient 0')
    print('sparse ring: independent finite-excursion comparisons',tests)
    print('m=4, m=5 quadratic constants:',format(c4,'.13g'),format(c5,'.13g'))
    print('author replay: PASS')


if __name__=='__main__':
    main()
