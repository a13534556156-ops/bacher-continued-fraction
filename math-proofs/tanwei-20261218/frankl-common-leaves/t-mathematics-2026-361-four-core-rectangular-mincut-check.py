#!/usr/bin/env python3
"""TV #361: exact active-leaf and rectangular four-core certificates."""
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

def masks(s):
 C=1<<s
 P=[[sum(1<<p[i] for i in range(s) if x>>i&1) for x in range(C)]
    for p in permutations(range(s))]
 n=0
 for b in range(1<<(C-1),1<<C):
  a=tuple(x for x in range(C) if b>>x&1)
  if not all(x|y in a for x in a for y in a):continue
  if min(sum(1<<p[x] for x in a) for p in P)!=b:continue
  yield a

def envelope(s,L,g):
 C=1<<s
 t={x:g+L*Q(2*x.bit_count()-s,s) for x in range(C)}
 K=max(0,ceil(max(t[x]+1 for x in range(C-1))))
 norm=lcm(*(v.denominator for v in t.values()))*(1<<K)
 val={(x,k):int(norm*Q(k-t[x],1<<k)) for x in range(C) for k in range(K+1)}
 counter=0;best=None;wits=[]
 for a in masks(s):
  counter+=1
  pairs=[(x,k) for x in a if x!=C-1 for k in range(1,K+1)]
  I={pair:i+2 for i,pair in enumerate(pairs)}
  w={(x,k):val[x,k]-val[x,k-1] for x,k in pairs}
  allpos=sum(v for v in w.values() if v>0)
  INF=sum(abs(v) for v in w.values())+1
  f=Flow(len(I)+2); E=[]
  def add(x,y,c):
   E.append((x,y,c));f.edge(x,y,c)
  for (x,k),j in I.items():
   wc=w[x,k]
   if wc>0:add(0,j,wc)
   if wc<0:add(j,1,-wc)
   if k>1:add(j,I[x,k-1],INF)
   for y in a:
    if y!=x and y&x==y:add(j,I[y,k],INF)
  z,cut=f.maximum(0,1)
  opt=sum(val[x,0] for x in a)+allpos-z
  ds={x:sum(I[x,k] in cut for k in range(1,K+1) if (x,k) in I) for x in a}
  assert opt==sum(val[x,ds[x]] for x in a)
  if best is None or opt>best:best=opt;wits=[]
  if opt==best:wits.append((a,tuple(ds.values())))
  if opt==0:
   for node in I.values():
    forced=Flow(len(I)+2)
    for x,y,c in E:forced.edge(x,y,c)
    if node in cut:forced.edge(node,1,INF)
    else:forced.edge(0,node,INF)
    z2,_=forced.maximum(0,1)
    assert z2>z,('nonunique tight rectangular depth',a,node)
 return K,norm,counter,Q(best,norm),wits

from collections import Counter
from time import monotonic
def exact_active(m,L,G):
 s=4;root=(1<<s)-1
 n=(1<<s)*(1<<m)
 gs=[root]+[root|((1<<s)<<i) for i in range(m)]
 lv=[m-2*(x>>s).bit_count() for x in range(n)]
 uv=[Q(2*(x&root).bit_count()-s,s) for x in range(n)]
 qr=[Q(lv[x])-L*uv[x]-G for x in range(n)]
 d=lcm(*(v.denominator for v in qr))
 costs=[int(v*d) for v in qr]
 place=list(range(n//8))
 pos=sorted((x for x in range(n) if costs[x]>0),key=lambda x:-costs[x])
 pmsk=sum(1<<x for x in pos)
 def bits(x):
  while x:
   b=x&-x;yield b.bit_length()-1;x^=b
 def score_table(cost):
  vals=[[sum(cost[8*k+j] for j in bits(z)) for z in range(256)] for k in place]
  return lambda x:sum(vals[k][(x>>(8*k))&255] for k in place)
 value=score_table(costs); upside=score_table([max(x,0) for x in costs])
 def tab(x):
  # distinct target indices packed with a bitwise OR in case intersection makes collisions
  return [[sum(1<<j for j in set(x|(8*k+j) for j in bits(z))) for z in range(256)] for k in place]
 gclose={}
 for x in pos:
  hc={x}
  for g in gs:hc|={y|g for y in hc}
  gclose[x]=sum(1<<x for x in hc)
 tab={x:tab(x) for x in pos}
 def closure(x,F):
  H=F|gclose[x];T=tab[x]
  for k in place:H|=T[k][(F>>(8*k))&255]
  return H
 pos_order={x:(value(gclose[x]),-upside(gclose[x]),-costs[x],x) for x in pos}
 count=0;start=monotonic()
 def dfs(F,forb,q,v,up):
  nonlocal count
  count+=1
  assert v<=0,(m,F,list(bits(F)),v)
  if not q or v+up<=0:return
  x=min(bits(q),key=pos_order.__getitem__)
  b=1<<x
  H=closure(x,F)
  left=q^b
  if H&forb==0:
   added=H^F
   dfs(H,forb,left&~H,v+value(added),up-upside(q&H))
  dfs(F,forb|b,left,v,up-costs[x])
 dfs(0,0,pmsk,0,upside(pmsk))
 print('exact',m,L,G,'positive rows',len(pos),'calls',count)

def static_four():
 a=(Q(1,2),Q(1,2),Q(73,64),Q(17,8))
 b=(Q(1,2),Q(1,2),Q(55,192),Q(1,8))
 L=Q(447,128);g=Q(157,128)
 for i in range(4):
  assert all(d<=a[i]+((1<<d)-1)*b[i] for d in range(1,5))
  assert 1<<4 >= 1/b[i]  # After d=4 every capacity increment is >=1.
 n=z=0
 for t in range(1<<15,1<<16):
  A={x for x in range(16) if t>>x&1}
  if not all(x|y in A for x in A for y in A):continue
  I={x for x in range(15) if x not in A and all(x|y in A for y in A)}
  price=sum(a[x.bit_count()] for x in A-{15})+sum(b[x.bit_count()] for x in I)
  cap=sum(g+L*(Q(x.bit_count(),2)-1) for x in A)
  assert price<=cap
  n+=1;z+=price==cap
 assert n==4542 and z==11
 print('static all-leaf bound',g,'checked',n,'labelled fibres;',z,'tight.')

def check_test(f,s,m):
 C=1<<s;G=[C-1]+[C-1|(C<<j) for j in range(m)]
 assert all(x|y in f for x in f for y in f)
 assert all(x|g in f for x in f for g in G)
 u=sum(Q(2*(x&(C-1)).bit_count()-s,s*len(f)) for x in f)
 P=Q(sum(m-2*(x>>s).bit_count() for x in f),len(f))
 return u,P

if __name__=='__main__':
 exact_active(1,Q(7,5),Q(4,5))
 exact_active(2,Q(75,17),Q(15,17))
 w1={*range(4),8,9,10,11,15,31}
 assert check_test(w1,4,1)==(0,Q(4,5))
 a={x|z<<4 for x in (0,1,2,3,15) for z in range(4)}
 b={x for x in range(16)}|{15|z<<4 for z in range(1,4)}
 assert check_test(a,4,2)==(-Q(1,5),0)
 assert check_test(b,4,2)==(Q(3,19),Q(30,19))
 t=Q(19,34)
 assert (1-t)*(-Q(1,5))+t*Q(3,19)==0 and t*Q(30,19)==Q(15,17)
 for s,L,g,n in ((3,Q(7,2),Q(7,18),28),(4,Q(75,17),Q(15,17),330)):
  e=envelope(s,L,g)
  assert e[2:4]==(n,0) and len(e[-1])==2
  print('rectangular all-leaf optimum certified',s,e)
 static_four()
