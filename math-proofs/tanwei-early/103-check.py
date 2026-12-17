"""探微｜article 103. Python 3.10+. Exact, no external files or dependencies."""
from itertools import product
from math import prod
from fractions import Fraction as F
B=[(0,1,3),(1,5,7),(2,6,7),(3,6,8),(2,4,5),(0,3,5),(1,2,6),(4,7,8),(0,4,8)]
def trans(B):
 out=[[] for row in B]
 for i,row in enumerate(B):
  for j in row: out[j].append(i)
 return list(map(tuple,out))
def rank(B):
 rows={}
 for e in B:
  x=sum(1<<i for i in e)
  while x:
   j=x.bit_length()-1
   if j not in rows: rows[j]=x;break
   x ^= rows[j]
 return len(rows)
def enum(B):
 masks=[sum(1<<i for i in e) for e in B]
 L=[a for a in range(1<<len(B)) if all((a&m).bit_count()%2==0 for m in masks)]
 z=sum(prod((-1,0,2,0)[(a&m).bit_count()] for m in masks) for a in range(1<<len(B)))
 return L,z
assert enum(B)==([0,340],-65)
assert enum(trans(B))==([0,287],511)
print('binary test',enum(B),enum(trans(B)))
def lift(k,s):
 A=[]
 for i,e in enumerate(B):
  for a in range(s):
   row=[s*j+((a+(k==0 and i==j==2))%s) for j in e]
   row.extend(s*i+((a+d)%s) for d in range(-k,k+1) if d)
   A.append(tuple(sorted(row)))
 return A
for k in range(7):
 good=[]
 for s in (3,5,7,11,13,17,19,23,29,31,37,41,43):
  if 2*k>=s:continue
  A=lift(k,s)
  if rank(A)!=len(A)-1: continue
  for U,b in ((A,340),(trans(A),287)):
   assert len(set(U))==len(U)
   assert all(len(set(e))==3+2*k for e in U)
   assert all(sum((b>>(j//s))&1 for j in row)%2==0 for row in U)
   R={0}
   while True:
    X=R.union(*(row for row in U if not R.isdisjoint(row)))
    if X==R:break
    R=X
   assert len(R)==len(U)
  good.append(s)
  if len(good)==3:break
 assert good
 print('r',2*k+3,'admissible sample primes',good)
# Exactly solve the ordinary Vandermonde system for three columns
# and confirm coefficients simultaneously for four nonzero-mean vectors.
degrees=[3,5,7]; arities=[1,2,2]; R=100
def solve(A,b):
 n=len(b); L=[list(map(F,x))+[F(z)] for x,z in zip(A,b)]
 for i in range(n):
  k=next(k for k in range(i,n) if L[k][i]); L[i],L[k]=L[k],L[i]
  L[i]=[x/L[i][i] for x in L[i]]
  for k in range(n):
   if k!=i:
    L[k]=[x-L[k][i]*y for x,y in zip(L[k],L[i])]
 return [x[-1] for x in L]
tests=[((1,0),(1,2,-4)),((0,1),(-1,-3,1)),((1,1),(0,5,-2)),((2,-1),(3,-2,4))]
Z=[]
for v,c in tests:
 a=F(sum(v),2)
 beta=solve([[2**(j*d) for j in range(3)] for d in degrees],
            [F(k,R**d)*a**(r-d) for k,r,d in zip(c,arities,degrees)])
 for j,x in enumerate(beta):
  if x:
   Z.append((abs(x),tuple((1 if x>0 else -1)*R*2**j*y for y in v)))
assert sum(w for w,v in Z)<=1
for i,(r,d) in enumerate(zip(arities,degrees)):
 for y in product((0,1),repeat=r):
  got=sum(w*F(sum(v),2)**(d-r)*prod(v[j] for j in y) for w,v in Z)
  assert got==sum(c[i]*prod(v[j] for j in y) for v,c in tests)
print('simultaneous exact kernels OK',len(Z),'active columns')
