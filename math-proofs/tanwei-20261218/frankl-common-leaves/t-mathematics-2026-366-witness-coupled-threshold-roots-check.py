#!/usr/bin/env python3
"""TV #366: integral flow controls for witness-compatible threshold composition."""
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



from math import prod
from fractions import Fraction as Q
from itertools import combinations, product

def roots(tree):
    if isinstance(tree,int):return (1<<tree,)
    k,*nodes=tree
    ch=[roots(node) for node in nodes]
    return tuple(sorted(set(sum(selected) for J in combinations(range(len(ch)),k)
                       for selected in product(*(ch[j] for j in J)))))

def uncapped_flow(left,right,need,cap,adj):
    ls=len(left)
    rid={x:i+2+ls for i,x in enumerate(right)}
    F=Flow(2+ls+len(right))
    big=sum(need)
    for i,x in enumerate(left):
        F.edge(0,i+2,need[i])
        for y in adj(x):
            F.edge(i+2,rid[y],big)
    for j,y in enumerate(right):F.edge(rid[y],1,cap[j])
    val,_=F.maximum(0,1)
    assert val==big

def check(tree):
    r=roots(tree)
    all_old=0
    for q in r:all_old|=q
    assert 1<<all_old.bit_length()==all_old+1
    L=[x for x in range(all_old+1) if all(x&z!=z for z in r)]
    U=sorted(set(range(all_old+1))-set(L))
    J={0}
    for z in r:J|={y|z for y in J}
    uncapped_flow(L,U,[len(U)]*len(L),[len(L)]*len(U),
                  lambda x:{x|y for y in J if y})
    return len(r),Q(len(L),all_old+1)

def ranks(weights,i,j):
    n=len(weights)
    L=[x for x in range(1<<n) if x.bit_count()==i]
    U=[x for x in range(1<<n) if x.bit_count()==j]
    wt=lambda x:prod(v for k,v in enumerate(weights) if x>>k&1)
    w=[wt(x) for x in L]
    v=[wt(x) for x in U]
    uncapped_flow(L,U,[x*sum(v) for x in w],[x*sum(w) for x in v],
                  lambda x:[y for y in U if y&x==x])

if __name__=='__main__':
    for w in ((1,2,3),(2,5,11,13),(1,1,17,42,123),(2,3,4,5,6,7)):
        for i,j in combinations(range(len(w)+1),2):ranks(w,i,j)
    trees=[(2,(1,0,1),(2,2,3,4),(1,5,6),(1,7,8)),
           (3,0,1,2,3,4,5),(1,(2,(3,0,1,2,3),(1,4,5)),(3,6,7,8,9)),
           (2,(3,0,1,2),(1,3,4)),(2,(2,0,1,2),3,(1,4,5))]
    for tree in trees:print('read-once witness-compatible flow',check(tree))
    assert check(trees[3])[1]==Q(29,32)
    assert (Q(9,10)*(-Q(1,9))+Q(1,10)*Q(4,9))==-Q(1,18)
    assert Q(1,10)*(-Q(1,3))==-Q(1,30)
