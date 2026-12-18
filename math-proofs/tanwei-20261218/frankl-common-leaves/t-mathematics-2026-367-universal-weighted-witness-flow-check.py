#!/usr/bin/env python3
"""TV #367: weighted monotone pooling and witness-compatible flows."""
from fractions import Fraction as Q
from math import lcm,ceil,prod
from collections import deque
from itertools import permutations
import time

class Flow:
 def __init__(self,n): self.G=[[] for _ in range(n)]
 def edge(self,x,y,c):
  G=self.G;G[x].append([y,c,len(G[y])]);G[y].append([x,0,len(G[x])-1])
 def maximum(self,s,t):
  G=self.G;total=0
  while True:
   dep=[-1]*len(G);dep[s]=0;q=deque([s])
   while q:
    x=q.popleft()
    for y,c,r in G[x]:
     if c and dep[y]<0:dep[y]=dep[x]+1;q.append(y)
   if dep[t]<0:return total,{x for x in range(len(G)) if dep[x]>=0}
   idx=[0]*len(G)
   def dfs(x,w):
    if x==t:return w
    while idx[x]<len(G[x]):
     y,c,r=G[x][idx[x]]
     if c and dep[y]==dep[x]+1:
      f=dfs(y,min(w,c))
      if f:
       G[x][idx[x]][1]-=f;G[y][r][1]+=f
       return f
     idx[x]+=1
    return 0
   while (f:=dfs(s,10**30)):total+=f

from fractions import Fraction as Q
from math import lcm,ceil
from collections import deque
from itertools import permutations
import time

class Flow:
 def __init__(self,n): self.G=[[] for _ in range(n)]
 def edge(self,x,y,c):
  G=self.G;G[x].append([y,c,len(G[y])]);G[y].append([x,0,len(G[x])-1])
 def maximum(self,s,t):
  G=self.G;total=0
  while True:
   dep=[-1]*len(G);dep[s]=0;q=deque([s])
   while q:
    x=q.popleft()
    for y,c,r in G[x]:
     if c and dep[y]<0:dep[y]=dep[x]+1;q.append(y)
   if dep[t]<0:return total,{x for x in range(len(G)) if dep[x]>=0}
   idx=[0]*len(G)
   def dfs(x,w):
    if x==t:return w
    while idx[x]<len(G[x]):
     y,c,r=G[x][idx[x]]
     if c and dep[y]==dep[x]+1:
      f=dfs(y,min(w,c))
      if f:
       G[x][idx[x]][1]-=f;G[y][r][1]+=f
       return f
     idx[x]+=1
    return 0
   while (f:=dfs(s,10**30)):total+=f


from itertools import product
from random import Random
def graph(s,R):
    J={0}
    for r in R:J|={x|r for x in J}
    D=[x for x in range(1<<s) if all(x&r!=r for r in R)]
    U=sorted(set(range(1<<s))-set(D))
    return D,U,{x:{x|j for j in J if j} for x in D}

def hall(s,R,w,strict=False):
    d,u,N=graph(s,R)
    p=sum(w[x] for x in d);q=sum(w[y] for y in u)
    F=Flow(len(d)+len(u)+2)
    I={y:2+len(d)+j for j,y in enumerate(u)}
    for i,x in enumerate(d,2):
        F.edge(0,i,q*w[x])
        for y in N[x]:F.edge(i,I[y],p*q+1)
    for y in u:F.edge(I[y],1,p*w[y])
    val,_=F.maximum(0,1)
    assert val==p*q
    if strict and len(d)<=16:
        for m in range(1,(1<<len(d))-1):
            B=[x for i,x in enumerate(d) if m>>i&1]
            Y=set.union(*(N[x] for x in B))
            assert p*sum(w[y] for y in Y)>q*sum(w[x] for x in B)
    return d,u,N

def pweights(prob):
    n=len(prob)
    return [prod(a.numerator if x>>i&1 else a.denominator-a.numerator
                 for i,a in enumerate(prob)) for x in range(1<<n)]

def pool_check(s,R,prob):
    weig=pweights(prob)
    d,u,N=hall(s,R,weig)
    ran=Random(367)
    for k in range(1,min(len(d)+1,12)):
        b=ran.sample(d,k)
        C=set(b)|set.union(*(N[x] for x in b))
        g=[Q(int(x in C)) for x in range(1<<s)]
        p0=sum(weig[x]*g[x] for x in d)
        p1=sum(weig[x]*g[x] for x in u)
        for i in range(s):
            p=prob[i]
            for x in range(1<<s):
                if x>>i&1:continue
                y=x|(1<<i)
                a,b=g[x],g[y]
                v=(1-p)*a+p*b
                g[x]=min(a,v);g[y]=max(b,v)
            assert all(g[x]<=g[x|r] for x in range(1<<s) for r in R)
            assert all(g[x]<=g[x|(1<<j)] for j in range(i+1) for x in range(1<<s))
            assert sum(weig[x]*g[x] for x in d)==p0
            assert sum(weig[x]*g[x] for x in u)==p1

def examples():
    count=0
    for q in range(1,1<<15):
        r=[x for x in range(1,16) if q>>(x-1)&1]
        if any(x!=y and x&y==x for x,y in product(r,r)):continue
        hall(4,r,[1]*16,strict=(15==__import__('functools').reduce(int.__or__,r)))
        hall(4,r,pweights((Q(1,4),Q(2,3),Q(3,7),Q(4,9))))
        count+=1
    assert count==166
    print('All 166 nontrivial monotone functions on four variables: exact uniform and biased flows.')
    for R in ((3,12,17),(7,11,22,25),(3,5,6,24),(11,21,26,28)):
        pool_check(5,R,(Q(1,3),Q(2,7),Q(4,5),Q(5,11),Q(7,9)))
    print('Pooling preserves root inequalities, imposed coordinate order and both masses.')

if __name__=='__main__':
    examples()
