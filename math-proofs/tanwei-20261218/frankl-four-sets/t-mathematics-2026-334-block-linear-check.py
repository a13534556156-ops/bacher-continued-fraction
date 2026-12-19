"""TV #334: block-linear Frankl complete certificates and charging tests."""
from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement
from math import prod

def D(t,b=2):return b**t-1
def beta(ws,b=2):
    w=sorted(ws)
    return min((sum(w[:i])/D(i,b) for i in range(1,len(w)+1)),default=Q(0))

def byedge(E,n):
    L=[[] for _ in range(n)]
    for e in E:
        assert len(set(e))==len(e)>=2
        for i in e:L[i].append(e)
    assert all(L)
    assert all(len(set(e)&set(f))<=1 for e,f in combinations(E,2))
    return L

def certificate(E,s,w,theta=Q(1)):
    L=byedge(E,len(s));A={}
    for i,edges in enumerate(L):
        b=[beta([w[j] for j in e if j!=i for _ in range(s[j])])/s[i] for e in edges]
        total=sum(b)
        assert total>=theta*w[i]
        for e,r in zip(edges,b): A[i,e]=theta*w[i]*r/total if total else 0
    for i,J in enumerate(L):assert sum(A[i,e] for e in J)==theta*w[i]
    return A

def latin(m):
    return [(a,m+b,2*m+(a+b)%m) for a,b in product(range(m),repeat=2)]

def example():
    E=latin(8)
    A=certificate(E,[2]*24,[Q(1)]*24)
    assert set(A.values())=={Q(1,8)}
    # Remove four triples at a=0 and b=0..3.
    P=[e for e in E if not(e[0]==0 and e[1]<12)]
    w=[Q(1,2)]+[Q(1)]*7+([Q(9,10)]*4+[Q(1)]*4)*2
    C=certificate(P,[2]*24,w)
    assert len(P)==60
    assert min(map(len,byedge(P,24)))==4
    assert min(
      sum(beta([w[j] for j in e if j!=i],4) for e in L)-w[i]
      for i,L in enumerate(byedge(P,24)))==Q(1,150)
    print("Latin8",len(E),"edges; irregular",len(P),"edges, min-degree 4, min weight slack",Q(1,150))
    m=7;n=3*m
    E=latin(m)
    A=certificate(E,[2]*n,[Q(1)]*n,Q(14,15))
    assert all(x==Q(2,15) for x in A.values())
    L=15**7*2**(2*n-2-4*7)
    expbal=-Q(L,15)
    rounds=2**(2*n)//(-expbal)+1
    assert 2**(2*n)+rounds*expbal<0
    print("Latin7",len(E),"edges; quantitative .",Q(14,29),"normalized old balance",Q(-1,15),
          "literal tag bound",int(rounds)*n)

def check_local():
    bcount=0;wcount=0
    for k in range(2,6):
        for s in product((1,2),repeat=k):
            # generic asymmetric nonnegative block weights
            for w in ((Q(i+1) for i in range(k)),(Q(k-i,i+1) for i in range(k)),(Q(i%2) for i in range(k))):
                w=tuple(w)
                a=[beta([w[j] for j in range(k) if j!=i for _ in range(s[j])])/s[i] for i in range(k)]
                for u in product(*(range(v+1) for v in s)):
                    h=sum(u);W=sum(x*y for x,y in zip(u,w))
                    for b in product(*(range(v+1) for v in u)):
                        C=sum(b)
                        if sum(v>0 for v in b)<2:continue
                        assert 2**(h-C)*sum(x*y for x,y in zip(a,b))<=W
                        if C==3 and 2 in b:bcount+=1
                        wcount+=1
    print("exact local multi-block charges",wcount,"exceptional (2,1) classes",bcount)

def avgcheck():
    n=0
    for K in range(1,8):
        for y in combinations_with_replacement(map(Q,range(1,7)),K+1):
            b=[beta(y[:i]+y[i+1:],4) for i in range(K+1)]
            assert sum(x/z for x,z in zip(b,y))>=Q(K*(K+1),D(K,4))
            assert all(beta([x for x in y[:i]+y[i+1:] for _ in range(2)])/2==b[i] for i in range(K+1))
            n+=1
    print("base-4 averaging and whole-pair minimizers",n,"control profiles")

def tiny_negative():
    # One six-set on 3 prescribed pairs; each center has a length-4 petal.
    blocks=[3,12,48];base={0,63};tests=[]
    for i,c in enumerate(blocks):
        pet=63^c
        t={x for x in range(64) if (x&c)==0 or ((x&c)==c and (x&pet)==pet)}
        assert len(t)==17 and base<=t
        assert all((a|b) in t for a,b in product(t,repeat=2))
        tests.append(t)
    tag=(7<<6)
    F=set(base)
    for i,t in enumerate(tests):F|={x|(tag^(1<<(6+i))) for x in t}
    F|={x|tag for x in range(64)}
    assert len(F)==117 and all((a|b) in F for a,b in product(F,repeat=2))
    bal=[2*sum(x>>i&1 for x in F)-len(F) for i in range(9)]
    assert bal==[-13]*6+[79]*3
    print("explicit non-FC single six-set extension",len(F),"balances",bal)
if __name__=="__main__":
    example();check_local();avgcheck();tiny_negative()
