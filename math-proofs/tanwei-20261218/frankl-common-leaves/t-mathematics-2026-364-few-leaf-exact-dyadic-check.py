#!/usr/bin/env python3
"""TV #364 exact finite controls, standard library only."""
from fractions import Fraction as Q
from math import ceil

def fd(z):
 k=(z-1).bit_length()
 if k==0:return 0
 b=1<<(k-1);r=z-b
 return b*(k-1)//2+r*k-sum(i.bit_count() for i in range(r))

def ell(s,m):
 r=(1<<m)-1
 K=s*r+m*(1<<(m-1))
 j=0
 while (1<<j)+Q(r*(j+2),2)<K:j+=1
 return j,r,K

def exact_c(s,m):
 j,r,K=ell(s,m)
 return Q(j*(1<<j)+2*K,2*((1<<j)+r))

def lnint(x,p=10):
 assert 1<=x<=2
 t=(x-1)/(x+1)
 L=2*sum((t**(2*j+1)/ (2*j+1) for j in range(p)),Q())
 return L,L+2*t**(2*p+1)/((2*p+1)*(1-t*t))

def logupper(n):
 j=n.bit_length()-1
 L,_=lnint(Q(2));_,U=lnint(Q(n,1<<j))
 return j+U/L

def raw(s,m,d,h):
 T=(1<<s)-1
 return {x|z<<s for x in range(1<<s) for z in range(1<<m)
         if x==T and z or x<(1<<h) and not(z&((1<<d)-1))}

if __name__=='__main__':
 for k in range(1,12):
  n=1<<(k-1)
  for r in range(1,n):
   assert 2*fd(n+r)>n*(k-1)+r*(k+1)
 for n in (3,4,5,*range(9,16)):
  c=exact_c(n-1,1)
  assert c<Q(ceil(Q(n,int(c))),2)
 for h in (4,5):
  for n in (1<<h,(1<<(h+1))-1):
   assert Q(n+h*(1<<h)//2,(1<<h)+1)**2<Q(n,2)
 for s,ms in ((48,(2,)),(64,(2,3)),(96,(3,4)),(192,(4,5)),(512,(5,6))):
  B=(1<<s)-1
  lower=min(2*s+j-logupper(B+(1<<j))-Q(2*j*B,B+(1<<j)) for j in range(2*s+5))
  for m in ms:
   c=exact_c(s,m);j,r,K=ell(s,m)
   assert 2*c<m+lower and c*c<Q(s,2) and m<=j<s
   a=Q(r,r+1);w=Q(1,1<<(j-m))
   d=Q(m,s+m)*(s*(1-(2*a-1)*w)-(j-m))
   assert 0<d<m
   print('exact via finite criterion',s,m,c/(s+m),'cube dimension',j)
