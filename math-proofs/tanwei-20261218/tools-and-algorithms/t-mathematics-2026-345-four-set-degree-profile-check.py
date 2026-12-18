#!/usr/bin/env python3
"""TV #345 checks exact finite block degrees and profile reconstruction."""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
D={
 4:(7,11),
 6:(7,11,52),
 8:(7,11,52,224),
}
def ordered(sizes,tail=0):
    n=sum(sizes)+tail
    root=[]
    block_of=[]
    deg=[]
    G=set()
    i=0
    for s in sizes:
        R=[t<<i for t in D[s]]
        root+=R
        for j in range(i,i+s):
            r=sum(t>>j&1 for t in R)
            deg.append(i//2+r*(n-i-s))
            block_of.append(i)
        for x in range(i+s,n):
            for t in R:G.add(t|1<<x)
        i+=s
    block_of.extend([n]*tail)
    deg.extend([i//2]*tail)
    d=[sum(g>>j&1 for g in G) for j in range(n)]
    assert d==deg
    pair=lambda v:sum(g&v==v for g in G)
    mix=Counter(pair(1<<i|1<<j) for i,j in combinations(range(n),2) if block_of[i]!=block_of[j])
    assert len(mix)<=2 and mix[1]==mix[2]
    macro=Counter(pair(1<<i|1<<j) for i,j in combinations(range(n),2) if block_of[i]==block_of[j] and pair(1<<i|1<<j)>0)
    expect=Counter()
    p=0
    for s in sizes:
        L=n-p-s
        if L:expect[L]+=3*len(D[s])-2;expect[2*L]+=1
        p+=s
    assert macro==expect
    print('ordered sizes',sizes,'tail',tail,'n',n,'cross codegrees',mix,'internal',macro)
def integrate(x):
    # integral of alpha(t) with three distinct deterministic densities.
    a,b=Q(1,5),Q(3,5)
    return min(x,a)*Q(1,4)+max(Q(0),min(x,b)-a)*Q(2,3)+max(Q(0),x-b)*Q(1,9)
def greedy(n):
    p=0;v=0;B=0
    while p+4<=n:
        dev=v-n*integrate(Q(p,n))
        if dev<=0:s=4
        elif p+8<=n:s=8
        else:break
        p+=s; v+=s if s==4 else 0;B+=1
        assert -8<=v-n*integrate(Q(p,n))<=4
        assert abs(B-(p+n*integrate(Q(p,n)))/8)<=1
    print('bounded cumulative error',n,'used',p,'D2 points',v,'blocks',B)
def inversion():
    def f(x):
        return Q(5,32) if x<Q(1,5) else Q(5,24) if x<Q(3,5) else Q(5,36)
    def g(u):
        assert 0<u<1
        return Q(3,2)-2*f(1-u)+f(1-u/2)/2
    for i in range(1,31):
        u=Q(i,31)
        R=1-sum(g(u/2**i)/4**i for i in range(15))/2
        assert R-f(1-u)==Q(1,4**15)*(1-f(1-u/2**15))
    print('inverse profile identities',30)
if __name__=='__main__':
    for s,tt in [((4,4,4),0),((8,4,6,8),3),((6,6,6),2),((8,8,8),0),((4,6,8),0)]:
        ordered(s,tt)
    for n in (100,401,1000,8192):greedy(n)
    inversion()
