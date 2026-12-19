#!/usr/bin/env python3
"""#425 exact finite replay; no packages or data files."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

def degree(n,m,E,x):
    L=[0]*n;R=[0]*m
    for (i,j),a in zip(E,x):
        L[i]+=a; R[j]+=a
    return L,R

def atom_lists(n,m,E,x):
    inc=[[] for _ in range(n+m)]
    odd=[]
    for k,v in enumerate(x):
        if v%2:
            i,j=E[k]
            inc[i].append((k,0))
            inc[n+j].append((k,1))
            odd.append(k)
    mate={};starts=[]
    for i,ls in enumerate(inc):
        if len(ls)%2:
            assert i>=n
            starts.append(ls[-1][0])
        for k in range(0,len(ls)-1,2):
            a,b=ls[k:k+2]
            mate[a]=b;mate[b]=a
    covered=set()
    P=[]
    for u in starts+odd:
        if u in covered:continue
        e,s=u,1;A=[]
        while e not in covered:
            covered.add(e);A.append((e,s))
            b=mate.get((e,1-s))
            if b is None:break
            e,s=b
        closed=mate.get((A[-1][0],1-A[-1][1]))==(u,1)
        assert all(s==1-i%2 for i,(e,s) in enumerate(A)) and len(A)%2==0
        P.append(([(A[i][0],A[i+1][0]) for i in range(0,len(A),2)],closed))
    assert len(covered)==len(odd)
    return P

def sign_words(N,k):
    if N==0:
        yield []
    for k0 in range(min(k,N-1)+1):
        for jumps in combinations(range(1,N),k0):
            w=[]
            bounds=(0,*jumps,N)
            for i,(a,b) in enumerate(zip(bounds,bounds[1:])):
                w += [(-1)**i]*(b-a)
            yield w
            yield [-z for z in w]

def round_seats(n,m,E,x,H,cap,labels):
    K=len(labels[0]);S=2**H
    L,R=degree(n,m,E,x)
    start=x[:]
    def excess(R,S):return sum(max(0,a-S*c) for a,c in zip(R,cap))
    assert excess(R,S)==0 and L==[S]*n
    stats=defaultdict(int)
    for _ in range(H):
        P=atom_lists(n,m,E,x)
        for A,b in P: stats["closed" if b else "open"]+=1
        A=[e for A,b in P for e in A]
        dif=[[v-u for u,v in zip(labels[a],labels[b])] for a,b in A]
        assert all(all(x>=0 for x in w) or all(x<=0 for x in w) for w in dif)
        good=False
        for g in sign_words(len(A),K):
            stats["tested signs"]+=1
            if any(sum(s*v[j] for s,v in zip(g,dif))<0 for j in range(K)):continue
            T=R[:]
            for s,(a,b) in zip(g,A):
                T[E[a][1]]-=s; T[E[b][1]]+=s
            if excess(T,S)>excess(R,S)+2*K:continue
            good=True
            for s,(a,b) in zip(g,A): x[a]-=s; x[b]+=s
            assert all(0<=v<=S and v%2==0 for v in x)
            A1,R1=degree(n,m,E,x)
            assert A1==[S]*n and T==R1
            R=[v//2 for v in T]; x=[v//2 for v in x];S//=2
            break
        assert good
    assert excess(R,1)<=max(0,2*K-1)
    assert all(sum((a*2**H-b)*v[j] for a,b,v in zip(x,start,labels))>=0 for j in range(K))
    assert all(not x[i] for i,v in enumerate(start) if not v)
    return x,stats

def random_checks():
    gen=Random(425)
    stats=defaultdict(int); worst=defaultdict(int)
    for _ in range(440):
        n=gen.randrange(3,19);m=gen.randrange(2,9);g=gen.randrange(1,6);H=gen.randrange(1,5)
        cap=[n//m+(i<n%m)+gen.randrange(2) for i in range(m)]
        seats=[i for i,a in enumerate(cap) for _ in range(a)]
        x=[[0]*m for _ in range(n)]
        for i in range(2**H):
            gen.shuffle(seats)
            for j in range(n): x[j][seats[j]]+=1
        E=[(i,j) for i in range(n) for j in range(m) if x[i][j]]
        members=[[gen.randrange(3) for _ in range(g)] for _ in range(n)]
        labels=[]
        for i,j in E:
            u=gen.randrange(-10,21)
            labels.append([w*u for w in members[i]])
        q=[x[i][j] for i,j in E]
        z,T=round_seats(n,m,E,q,H,cap,labels)
        ov=sum(max(0,v-w) for v,w in zip(degree(n,m,E,z)[1],cap))
        worst[g]=max(worst[g],ov)
        for w,v in T.items():stats[w]+=v
    print("general random instances: 440",dict(stats),"max observed by dimension",dict(worst))

def cap_bound(N,closed,x,a,b):
    pair=sum(2 for u,v in zip(x,x[1:]) if u==1 and v==-1)
    if closed:return pair+ (2 if x[-1]==1 and x[0]==-1 else 0)
    return pair-a*x[0]+b*x[-1]

def local():
    cnt=0
    for n in range(1,11):
        for g in product((-1,1),repeat=n):
            s=sum(x!=y for x,y in zip(g,g[1:]))
            for a,b in product((0,1),repeat=2):
                val=cap_bound(n,False,g,a,b)
                assert val==s+(Q(1,2)-a)*g[0]+(b-Q(1,2))*g[-1]
                if s: assert val<=2*s
                else: assert val+cap_bound(n,False,[-v for v in g],a,b)==0
                if s:assert cap_bound(n,True,g,a,b)<=2*s
                else:assert cap_bound(n,True,g,a,b)==0
                cnt+=1
    print("trail-overflow identities:",cnt)

def two_rank():
    gen=Random(258);total=0
    for n in range(2,22):
        for c in (0,1):
            for _ in range(40):
                # c=0: open chain, c=1: closed chain.
                m=n+1-c
                a=gen.randrange(1,23);p=Q(a,23)
                members=[tuple(gen.randrange(2) for _ in range(2)) for _ in range(n)]
                w=[(gen.randrange(-5,10),gen.randrange(-5,10)) for _ in range(n)]
                target=[sum(v[j]*(u*p+t*(1-p)) for v,(u,t) in zip(members,w)) for j in range(2)]
                exist=False
                for start in range(n):
                    for size in range(n+1):
                        chosen={(start+i)%n for i in range(size)}
                        z=[i if i in chosen else (i+1)%m for i in range(n)]
                        h=[sum(v[j]*w[i][0 if i in chosen else 1] for i,v in enumerate(members)) for j in range(2)]
                        excess=n-len(set(z))
                        assert excess<=1
                        if all(x>=y for x,y in zip(h,target)):
                            exist=True;break
                    if exist:break
                assert exist
                total+=1
    print("two-utility cycle/path witnesses:",total)

def sharp_small():
    for g in range(2,13):
        m=g+g%2
        E=[(i,j) for i in range(g) for j in (i//2*2,i//2*2+1)]
        # With g odd the last student has a separate pair of schools.
        x=[1]*len(E)
        labels=[]
        for i,j in E:
            labels.append([int(k==i and j==i//2*2) for k in range(g)])
        # Direct lower calculation: each student must take their high option.
        high=[i//2*2 for i in range(g)]
        assert g-len(set(high))==g//2
        z,_=round_seats(g,m,E,x,1,[1]*m,labels)
        assert sum(max(0,v-1) for v in degree(g,m,E,z)[1])==g//2

if __name__=="__main__":
    random_checks()
    local()
    two_rank()
    sharp_small()
