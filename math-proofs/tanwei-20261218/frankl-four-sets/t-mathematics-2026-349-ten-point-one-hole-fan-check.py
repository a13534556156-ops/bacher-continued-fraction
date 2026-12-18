#!/usr/bin/env python3
"""TV #349 exact replay; no optimizer, package, network, or temp file."""
import itertools, base64, zlib
from fractions import Fraction
from random import Random
from math import lcm
from pathlib import Path
def archived(name):
    if '_ARCHIVE_DATA' in globals():
        return _ARCHIVE_DATA[name].strip()
    return Path(__file__).with_name(name).read_text(encoding='utf-8').strip()
def unpack(s):return json.loads(zlib.decompress(base64.b64decode(s)))
#!/usr/bin/env python3
"""TV #344: exact catalogue filter plus one positive mixed witness."""
from itertools import permutations,combinations,product
import json
N6=json.loads(r'''[[15,23,27,29,31,62,63],[15,23,27,39,31,47,55,61,62,63],[15,23,27,45,31,47,55,59,61,62,63],[15,23,27,60,31,47,55,59,61,62,63],[15,23,43,51,31,47,55,59,61,62,63],[15,23,43,53,31,47,55,59,61,62,63],[15,23,43,60,31,47,55,59,61,62,63],[15,23,57,58,31,47,55,59,61,62,63],[15,23,27,45,46,31,47,63],[15,23,27,45,60,31,47,61,63],[15,23,27,39,60,31,47,55,61,63],[15,23,27,45,54,31,47,55,59,63],[15,23,43,51,60,31,47,55,59,63],[15,23,43,53,58,31,47,55,59,63],[15,23,27,39,43,53,31,47,55,59,63],[15,23,27,39,45,57,31,47,55,59,61,63],[15,23,27,45,53,57,31,47,55,59,61,63],[7,27,45,31,47,62,63],[7,27,29,31,59,61,62,63],[7,15,27,31,55,59,61,62,63],[7,27,57,31,47,59,61,62,63],[7,27,60,31,47,59,61,62,63],[7,15,51,31,47,55,59,61,62,63],[7,27,29,58,31,59,61,63],[7,15,23,27,31,47,61,62,63],[7,15,23,27,31,59,61,62,63],[7,15,27,57,31,59,61,62,63],[7,15,27,60,31,47,61,62,63],[7,15,27,60,31,59,61,62,63],[7,15,51,57,55,59,61,62,63],[7,15,51,60,31,55,61,62,63],[7,15,51,60,55,59,61,62,63],[7,27,29,43,31,47,59,61,63],[7,27,57,60,31,47,59,61,63],[7,15,23,43,31,47,55,61,62,63],[7,15,23,43,31,47,59,61,62,63],[7,15,27,60,31,47,55,59,61,63],[7,15,51,60,31,47,55,59,61,63],[7,15,57,58,31,55,59,61,62,63],[7,27,43,57,31,47,55,59,61,63],[7,15,51,57,58,55,59,63],[7,15,27,43,60,31,47,59,63],[7,15,27,51,53,31,55,59,63],[7,15,27,51,60,31,55,59,63],[7,15,27,57,60,31,59,61,63],[7,15,51,57,60,55,59,61,63],[7,15,23,27,60,31,47,55,61,63],[7,15,23,27,60,31,47,59,61,63],[7,15,23,43,57,31,47,59,62,63],[7,15,23,43,60,31,47,55,61,63],[7,15,23,43,60,31,47,59,61,63],[7,15,23,57,58,31,59,61,62,63],[7,15,27,43,53,31,47,55,59,63],[7,15,27,43,57,31,47,59,61,63],[7,15,27,51,57,31,55,59,61,63],[7,15,27,45,51,31,47,55,59,63],[7,15,23,57,58,31,47,55,59,61,63],[7,15,27,45,57,31,47,55,59,61,63],[7,15,27,53,57,31,47,55,59,61,63],[7,15,51,53,57,31,47,55,59,61,63],[7,15,23,39,57,31,47,55,59,61,62,63],[7,15,23,39,57,58,31,47,55,59,63],[7,15,23,27,39,60,31,47,55,59,63],[7,15,23,27,43,57,31,47,55,59,63],[7,15,23,27,45,57,31,47,59,61,63],[7,15,23,43,51,57,31,47,55,59,63],[7,15,23,27,39,45,31,47,55,59,61,63],[7,15,23,27,39,57,31,47,55,59,61,63],[7,15,23,27,29,39,31,47,55,59,61,63],[7,25,31,47,59,62,63],[7,25,46,31,47,55,63],[7,25,39,31,47,55,62,63],[7,56,15,31,55,59,61,62,63],[7,11,15,60,55,59,63],[7,25,15,54,31,55,63],[7,25,39,58,31,59,63],[7,11,15,53,31,55,59,63],[7,11,15,53,31,55,61,63],[7,11,15,60,31,47,55,63],[7,25,15,39,31,47,62,63],[7,25,15,43,31,47,59,63],[7,25,15,57,31,47,62,63],[7,25,15,46,31,47,62,63],[7,25,39,57,31,47,62,63],[7,25,15,27,31,47,55,61,63],[7,56,15,51,31,55,59,61,63],[7,11,15,23,57,31,59,63],[7,11,15,23,60,31,47,63],[7,11,15,23,60,31,55,63],[7,11,15,23,53,31,47,55,63],[7,25,39,43,57,31,47,59,63],[7,56,15,23,27,31,59,61,63],[7,56,15,27,43,31,47,59,63],[7,56,15,27,60,31,47,59,63],[7,56,15,27,60,31,59,61,63],[7,56,15,51,60,31,55,59,63],[7,56,15,23,57,31,47,59,62,63],[7,56,15,23,57,31,59,61,62,63],[7,56,15,27,57,31,47,59,61,63],[7,25,15,23,39,31,47,55,59,61,63],[7,25,15,23,57,31,47,55,59,61,63],[7,25,15,39,57,31,47,55,59,61,63],[7,56,15,23,27,57,31,59,63],[7,56,15,23,57,58,31,47,59,63],[7,56,15,23,39,57,31,47,55,62,63],[7,56,15,23,27,39,31,47,55,59,63],[7,56,15,23,39,57,31,47,55,59,61,63],[7,25,15,23,27,39,57,31,47,55,59,63],[7,11,15,23,27,39,43,31,47,55,59,61,63],[7,11,15,23,27,39,43,51,31,47,55,59,63],[7,11,52,15,55,59,63],[7,11,52,15,31,47,55,63],[7,11,52,15,60,55,63],[7,11,52,15,23,31,55,63],[7,11,52,15,27,31,55,63]]''')
def transform(x,p):
    return sum(1<<j for i,j in enumerate(p) if x>>i&1)
def mapmasks(p):
    L=[0]
    for x in range(1,1<<len(p)):
        u=x&-x
        L.append(L[x^u] | 1<<p[u.bit_length()-1])
    return L
def small_catalog():
    assert len(N6)==115
    rows=[x for x in range(64) if x.bit_count() in (3,4)]
    ix={x:1<<i for i,x in enumerate(rows)}
    quad=sum(ix[x] for x in rows if x.bit_count()==4)
    allmax=set()
    perm=list(map(mapmasks,permutations(range(6))))
    for F in N6:
        H=[x for x in F if x in ix]
        assert len(F)==len(set(F))
        allmax.update(sum(ix[p[x]] for x in H) for p in perm)
    R=sum(ix[x] for x in (7,11,52))
    q=max((L&quad).bit_count() for L in allmax if L&R==R)
    assert q==2
    exists=set()
    for L in allmax:
        u=L
        while True:
            exists.add(u)
            if not u:break
            u=(u-1)&L
    assert len(exists)==56103
    print('FC(6) negative catalogue filters',len(allmax),len(exists),'D3 max quads',q)
    return ix,exists

P0=(7,11,112,176,832)
qC=tuple(sum(1<<v for v in C) for C in itertools.combinations(range(10),4))
def trans(x,p): return sum(1<<p[j] for j in range(len(p)) if x>>j&1)
def restrict(G,U):
 v=[j for j in range(10) if U>>j&1]
 return tuple(sorted(set(sum(1<<i for i,j in enumerate(v) if q>>j&1)
                  for q in G if q&U==q)))

CORE=unpack(archived('t-mathematics-2026-349-fan-certificates-core.b64'))
EXTRA,LEFT=unpack(archived('t-mathematics-2026-349-fan-certificates-extra-1.b64') +
                  archived('t-mathematics-2026-349-fan-certificates-extra-2.b64'))
assert not LEFT
LIU={"n":10,"blocks":[[1,2,3,4],[1,2,3,5],[1,2,4,5],[1,2,3,6],[1,2,4,6],[1,2,3,7],[1,2,4,7],[1,2,3,8],[1,2,4,8],[5,6,7,8],[1,2,3,9],[1,2,4,9],[5,6,7,9],[5,6,8,9],[1,2,3,10],[1,2,4,10],[5,6,7,10],[5,6,8,10],[5,7,9,10]],"block_masks":[15,23,27,39,43,71,75,135,139,240,263,267,368,432,519,523,624,688,848],"families":[{"point":1,"K_masks":[7,11],"K_sets":[[1,2,3],[1,2,4]],"multiplier":4770},{"point":2,"K_masks":[7,11],"K_sets":[[1,2,3],[1,2,4]],"multiplier":4770},{"point":3,"K_masks":[7],"K_sets":[[1,2,3]],"multiplier":1736},{"point":4,"K_masks":[11],"K_sets":[[1,2,4]],"multiplier":1736},{"point":5,"K_masks":[23,27,240,368,432,624,688,848],"K_sets":[[1,2,3,5],[1,2,4,5],[5,6,7,8],[5,6,7,9],[5,6,8,9],[5,6,7,10],[5,6,8,10],[5,7,9,10]],"multiplier":752},{"point":6,"K_masks":[39,43,240,368,432,624,688],"K_sets":[[1,2,3,6],[1,2,4,6],[5,6,7,8],[5,6,7,9],[5,6,8,9],[5,6,7,10],[5,6,8,10]],"multiplier":545},{"point":7,"K_masks":[71,75,240,368,624,848],"K_sets":[[1,2,3,7],[1,2,4,7],[5,6,7,8],[5,6,7,9],[5,6,7,10],[5,7,9,10]],"multiplier":395},{"point":8,"K_masks":[135,139,240,432,688],"K_sets":[[1,2,3,8],[1,2,4,8],[5,6,7,8],[5,6,8,9],[5,6,8,10]],"multiplier":267},{"point":9,"K_masks":[263,267,368,432,848],"K_sets":[[1,2,3,9],[1,2,4,9],[5,6,7,9],[5,6,8,9],[5,7,9,10]],"multiplier":256},{"point":10,"K_masks":[519,523,624,688,848],"K_sets":[[1,2,3,10],[1,2,4,10],[5,6,7,10],[5,6,8,10],[5,7,9,10]],"multiplier":256}],"combination":[-910,-910,-986,-986,-910,-1066,-1014,-884,-1066,-1066],"note":"family = all subsets avoiding the point, plus all supersets of a member of K; exact integers"}
def emb(n,G):
 T=[v for v in G if v.bit_count()==3]
 Q=[v for v in G if v.bit_count()==4]
 g=lambda x,n:[j for j in range(n) if x>>j&1]
 A=[g(x,n) for x in T]
 B=[g(x,10) for x in P0]
 LB=[t for x in B for t in itertools.permutations(x)]
 def sub(i,S,M):
  if i==len(A):
   R=[j for j in range(n) if j not in S]
   for h in itertools.permutations([j for j in range(10) if j not in M],len(R)):
    D={**S,**dict(zip(R,h))}
    yield tuple(sorted(trans(x,D) for x in Q))
   return
  for a in LB:
   if all((S.get(j,-1)==v if j in S else v not in M) for j,v in zip(A[i],a)):
    yield from sub(i+1,{**S,**dict(zip(A[i],a))},M|set(a))
 return set(sub(0,{},set()))

def check_certificate(C):
 n,G,w,k,T=C; W=sum(w); N=1<<n
 assert W>0 and all(type(z)==int and z>=0 for z in w) and type(k)==int and k>=0
 assert set(q.bit_count() for q in G)=={3,4}
 active=[0]*N
 for z in range(N):
  for q in G:
   if q&z==q:active[z]|=q
 assert active[-1]==N-1
 coef=[0]*N
 for x,y,z,a in T:
  assert type(a)==int and a>0
  assert x|z==z and x|active[z]==z
  coef[z]+=a;coef[x]-=a
  if y>=0:
   assert y|z==z and y|active[z]==z
   coef[x|y]+=a;coef[y]-=a
 assert coef==[2*sum(w[j] for j in range(n) if x>>j&1)-W-k*(int(x==N-1)-int(x==0))
               for x in range(N)]
 return ((N-1)*W+k-1)//k if k else None
TT=[check_certificate(c) for D,E,F in CORE for c in D]
EE=[check_certificate(c) for c in EXTRA]
assert max(TT)==9559
cuts=set()
for D,E,F in CORE:
 for n,G,*_ in D:cuts|={frozenset(r) for r in emb(n,G)}
assert len(cuts)==1465
for n,G,*_ in EXTRA:
 cuts|={frozenset(r) for r in emb(n,G)}
print("cert counts / terms / max shared leaves",
 [(len(D), sum(len(c[-1]) for c in D),len(E),F) for D,E,F in CORE],
 len(EXTRA),sum(len(c[-1]) for c in EXTRA),max(TT),max(EE), 'embedded cuts',len(cuts))
P0=(7,11,112,176,832)
def baseline(d=0):
 rs=P0
 return (*rs,*(r|1<<j for r in (rs[:2] if d==0 else rs[2:]) for j in (range(4,10) if d==0 else range(4))))
def local_maps():
 ix, exists=small_catalog()
 maps=[]
 for C in combinations(range(10),6):
    T=sum(1<<p for p in C)
    p={x:ix.get(sum(1<<i for i,j in enumerate(C) if x>>j&1),0) for x in range(1024) if x&T==x}
    maps.append(p)
 return maps,exists
maps,allow=local_maps()
GQ=set(qC)
perms=[]
for picks in itertools.product((0,1),repeat=4):
 p=list(range(10))
 for i,(u,v) in enumerate(((0,1),(2,3),(4,5),(8,9))):
  if picks[i]:p[u],p[v]=p[v],p[u]
 perms.append(p)
def crosscheck(d,holes,goal=18):
 F=set(baseline(d))-set(P0)-set(holes)
 H=F|{15}
 V=GQ-H-set(holes)
 v0=[sum(p.get(x,0) for x in (*P0,*H)) for p in maps]
 if any(z not in allow for z in v0):return None,0,0
 H0=GQ-set(holes)
 cut0=[e-H for e in cuts if e<=H0]
 if frozenset() in cut0:return None,0,0
 V-={next(iter(e)) for e in cut0 if len(e)==1}
 V={e for e in V if all(z+p.get(e,0) in allow for z,p in zip(v0,maps))}
 iD={e:i for i,e in enumerate(sorted(V))}
 cut1=[[] for e in V]
 for e in cut0:
  if not e<=V:continue
  a=sum(1<<iD[x] for x in e); j=a.bit_length()-1
  cut1[j].append(a^(1<<j))
 E=sorted(V)
 mt=[[ (i,p[e]) for i,p in enumerate(maps) if p.get(e,0)] for e in E]
 m=len(E);stats=[0]
 target=goal-len(H)
 def dfs(i,k,ss,lst):
  if not k:return lst
  stats[0]+=1
  for j in range(i,m-k+1):
   if any(a&ss==a for a in cut1[j]):continue
   L=mt[j]
   if any((v0[u]+z) not in allow for u,z in L):continue
   for u,z in L:v0[u]+=z
   y=dfs(j+1,k-1,ss|(1<<j),lst+[E[j]])
   for u,z in L:v0[u]-=z
   if y is not None:return y
  return None
 ans=dfs(0,target,0,[])
 return ans,m,stats[0]

def covered_exact():
 for d in (0,1):
  cert,rep,declared=CORE[d]
  F=set(baseline(d))-set(P0)
  U={q for q in qC if q&15 and q&1008 and q not in F}
  assert len(U)==182
  live=set()
  for e,u,j,p in rep:
   n,G,*_=cert[j]
   a=[i for i in range(10) if u>>i&1]
   assert len(a)==n and sorted(p)==list(range(n))
   K={trans(trans(q,p),a) for q in G}
   assert K<=set(P0)|F|{e}
   live|={trans(e,P) for P in perms}
  assert live<=U
  assert U-live==({387,643} if not d else set())
  assert set(declared)==({387} if not d else set())
  print("saturated direction",d,"quad candidates / excluded / unresolved",
        len(U),len(live),sorted(U-live))
def exact_one_hole():
 for d in (0,1):
  F=sorted(set(baseline(d))-set(P0))
  C=sorted({min(tuple(sorted(trans(x,p) for x in h)) for p in perms)
            for k in (0,1) for h in combinations(F,k)})
  assert len(C)==(5 if d==0 else 7)
  rows=[]
  for H in C:
   a,m,j=crosscheck(d,H)
   assert a is None
   ceiling=17
   while ceiling>15 and crosscheck(d,H,ceiling)[0] is None:
    ceiling-=1
   rows.append((H,m,j,ceiling))
  print("all hole orbit reps / optional width / search nodes / certified upper",d,rows)
def hole_family(G,z,req=None):
 K=[x for x in G if x>>z&1] if req is None else req
 F=[x for x in range(1024) if not x>>z&1 or any(x&e==e for e in K)]
 S=set(F)
 assert set(G)<=S
 assert all((x|y) in S for x in F for y in F if y>=x)
 return [2*sum(x>>j&1 for x in F)-len(F) for j in range(10)]
def neg_standard():
 for d in (0,1):
  G=(*baseline(d),15,240,960)
  M=[hole_family(G,j) for j in range(10)]
  A=[[Fraction(M[j][i]) for j in range(10)]+[Fraction(-1)] for i in range(10)]
  for i in range(10):
   j=next(j for j in range(i,10) if A[j][i])
   A[i],A[j]=A[j],A[i];f=A[i][i]
   A[i]=[a/f for a in A[i]]
   for j in range(10):
    if j==i:continue
    f=A[j][i];A[j]=[a-f*b for a,b in zip(A[j],A[i])]
  w=[a[-1] for a in A]
  den=lcm(*(x.denominator for x in w))
  assert all(a>0 for a in w)
  assert all(sum(w[j]*M[j][i] for j in range(10))==-1 for i in range(10))
  print("15 quad negative example",d,"exact common deficit",den)
 Q=LIU["block_masks"]
 V=[0]*10
 for C in LIU["families"]:
  f=hole_family(Q,C["point"]-1,C["K_masks"])
  for j in range(10):V[j]+=f[j]*C["multiplier"]
 assert V==LIU["combination"] and max(V)<0
 print("Liu 19 authored negative test arithmetic",V)
def liu_limit():
 Q=LIU["block_masks"]
 ix,exists=small_catalog()
 maps=[]
 for C in combinations(range(10),6):
  T=sum(1<<p for p in C)
  p={x:ix.get(sum(1<<i for i,j in enumerate(C) if x>>j&1),0)
     for x in range(1024) if x&T==x}
  B=sum(p.get(x,0) for x in Q)
  maps.append((p,B))
 root=P0
 D2={tuple(sorted(transform(x,p) for x in root[:2])) for p in permutations(range(4))}
 D3={tuple(sorted(transform(x>>4,p) for x in root[2:])) for p in permutations(range(6))}
 L=[]
 for C in combinations(range(10),4):
     P=mapmasks(tuple(C));T=mapmasks(tuple(x for x in range(10) if x not in C))
     L.extend(tuple(sorted(tuple(P[x] for x in r)+tuple(T[x] for x in w))) for r in D2 for w in D3)
 assert len(L)==226800
 
 
 ans=[]
 for k in (0,1,2):
  DEL=list(combinations(range(len(Q)),k)); allmask=(1<<len(DEL))-1
  poss=[]
  for p,B in maps:
   rem=[p.get(x,0) for x in Q]; pR={x:w for x,w in p.items() if x.bit_count()==3}
   part={}
   for j,h in enumerate(DEL):
    bro=B-sum(rem[i] for i in h)
    part[bro]=part.get(bro,0)|(1<<j)
   poss.append((pR,B,part,{}))
  poss.sort(key=lambda z:-z[1].bit_count())
  cnt=0; HH=0
  for R in L:
   a=allmask
   for p,B,part,C in poss:
    cur=sum(p.get(x,0) for x in R)
    b=C.get(cur)
    if b is None:
     b=sum(mask for bro,mask in part.items() if bro+cur in exists)
     C[cur]=b
    a&=b
    if not a:break
   if a:
    cnt+=a.bit_count();HH|=a
  ans.append((cnt,HH.bit_count()))
 assert ans==[(0,0),(0,0),(16,4)]
 print("Liu retained 19,18,17: survivors of six filter / deletion sets",ans)
def remaining_control():
 rnd=Random(349)
 base=[sum(p.get(e,0) for e in P0) for p in maps]
 qq=sorted(qC)
 ix=[[(i,p[q]) for i,p in enumerate(maps) if p.get(q,0)] for q in qq]
 CAP=[(sum(1<<v for v in C),b) for k,b in ((7,9),(8,11),(9,15))
      for C in combinations(range(10),k)]
 for turn in range(100):
  ss=list(range(len(qq)));rnd.shuffle(ss)
  Q=set(); v=base[:]
  for i in ss:
   e=qq[i]
   if any(v[j]+a not in allow for j,a in ix[i]):continue
   Q.add(e)
   if any(h<=Q for h in cuts) or any(sum(e&u==e for e in Q)>w for u,w in CAP):
    Q.remove(e);continue
   for j,a in ix[i]:v[j]+=a
   if len(Q)==18:
    fans=[len(Q&(set(baseline(d))-set(P0))) for d in (0,1)]
    assert all(x<=10 for x in fans)
    print("18 quad uncaught control, not certified nonFC",sorted(Q),"fan counts",fans)
    return
 raise AssertionError("No uncaught control")
if __name__=='__main__':
 covered_exact()
 exact_one_hole()
 neg_standard()
 liu_limit()
 remaining_control()
