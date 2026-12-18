#!/usr/bin/env python3
"""TV #341: strict motif extensions, nine/eight-width and nested masks.
Standard library only; no optimization/sampling in the verification.
"""
import json
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, ceil, lcm, gcd
RAW={'M1':'123 124 134','M2':'123 124 125','M3':'123 134 145','M4':'123 134 156','M5':'123 145 167',
'T1':'123 124 345','T2':'123 345 156','X':'127 348 569 789','D':'125 346 578 678','E':'123 124 356 567',
'4':'135 237 458 678','E1':'123 124 356 467','E2':'123 124 356 456',
'P':'123 345 567 789 9ab','Z':'123 124 356 678 79a','Y':'124 346 578 678 129','C':'123 345 567 789 19a'
}
DATA=json.loads(r'''{"4":{"weights":[3,3,5,3,5,3,5,5]},"M1":{"degree":true},"M2":{"extensions":{"28":[5,5,4,4,4],"44":[21,21,18,18,10,8],"52":[21,21,18,10,18,8],"56":[21,21,10,18,18,8],"100":[15,15,13,9,9,6,6],"104":[15,15,9,13,9,6,6],"112":[15,15,9,9,13,6,6]}},"M3":{"degree":true},"M4":{"degree":true},"M5":{"extensions":{"14":[22,17,17,16,9,9,9],"22":[22,17,17,9,16,9,9],"26":[22,16,9,17,17,9,9],"28":[22,9,16,17,17,9,9],"38":[22,17,17,9,9,16,9],"42":[12,9,5,9,5,9,5],"44":[12,5,9,9,5,9,5],"50":[12,9,5,5,9,9,5],"52":[12,5,9,5,9,9,5],"56":[22,9,9,17,17,16,9],"70":[22,17,17,9,9,9,16],"74":[12,9,5,9,5,5,9],"76":[12,5,9,9,5,5,9],"82":[12,9,5,5,9,5,9],"84":[12,5,9,5,9,5,9],"88":[22,9,9,17,17,9,16],"98":[22,16,9,9,9,17,17],"100":[22,9,16,9,9,17,17],"104":[22,9,9,16,9,17,17],"112":[22,9,9,9,16,17,17],"134":[22,14,14,10,10,10,10,8],"138":[21,16,10,16,10,9,9,8],"140":[21,10,16,16,10,9,9,8],"146":[21,16,10,10,16,9,9,8],"148":[21,10,16,10,16,9,9,8],"152":[22,10,10,14,14,10,10,8],"162":[21,16,10,9,9,16,10,8],"164":[21,10,16,9,9,16,10,8],"168":[21,9,9,16,10,16,10,8],"176":[21,9,9,10,16,16,10,8],"194":[21,16,10,9,9,10,16,8],"196":[21,10,16,9,9,10,16,8],"200":[21,9,9,16,10,10,16,8],"208":[21,9,9,10,16,10,16,8],"224":[22,10,10,10,10,14,14,8],"386":[25,17,13,12,12,12,12,8,8],"388":[25,13,17,12,12,12,12,8,8],"392":[25,12,12,17,13,12,12,8,8],"400":[25,12,12,13,17,12,12,8,8],"416":[25,12,12,12,12,17,13,8,8],"448":[25,12,12,12,12,13,17,8,8]}},"T1":{"weights":[14,14,15,15,8]},"T2":{"weights":[5,3,5,3,5,3]},"X":{"extensions":{"7":[14,14,15,8,4,4,16,14,11],"11":[14,14,8,15,4,4,16,14,11],"13":[15,8,14,14,4,4,14,16,11],"14":[8,15,14,14,4,4,14,16,11],"19":[14,14,4,4,15,8,16,11,14],"21":[2,1,2,1,2,1,2,2,2],"22":[1,2,2,1,2,1,2,2,2],"25":[2,1,1,2,2,1,2,2,2],"26":[1,2,1,2,2,1,2,2,2],"28":[4,4,14,14,15,8,11,16,14],"35":[14,14,4,4,8,15,16,11,14],"37":[2,1,2,1,1,2,2,2,2],"38":[1,2,2,1,1,2,2,2,2],"41":[2,1,1,2,1,2,2,2,2],"42":[1,2,1,2,1,2,2,2,2],"44":[4,4,14,14,8,15,11,16,14],"49":[15,8,4,4,14,14,14,11,16],"50":[8,15,4,4,14,14,14,11,16],"52":[4,4,15,8,14,14,11,14,16],"56":[4,4,8,15,14,14,11,14,16],"76":[8,8,16,16,3,3,20,16,10],"84":[8,8,13,5,13,5,20,13,13],"88":[8,8,5,13,13,5,20,13,13],"100":[8,8,13,5,5,13,20,13,13],"104":[8,8,5,13,5,13,20,13,13],"112":[8,8,3,3,16,16,20,10,16],"131":[16,16,8,8,3,3,16,20,10],"145":[13,5,8,8,13,5,13,20,13],"146":[5,13,8,8,13,5,13,20,13],"161":[13,5,8,8,5,13,13,20,13],"162":[5,13,8,8,5,13,13,20,13],"176":[3,3,8,8,16,16,10,20,16],"259":[16,16,3,3,8,8,16,10,20],"261":[13,5,13,5,8,8,13,13,20],"262":[5,13,13,5,8,8,13,13,20],"265":[13,5,5,13,8,8,13,13,20],"266":[5,13,5,13,8,8,13,13,20],"268":[3,3,16,16,8,8,10,16,20],"515":[39,39,23,23,23,23,56,48,48,24],"517":[13,8,13,8,5,5,14,14,12,7],"518":[8,13,13,8,5,5,14,14,12,7],"521":[13,8,8,13,5,5,14,14,12,7],"522":[8,13,8,13,5,5,14,14,12,7],"524":[23,23,39,39,23,23,48,56,48,24],"529":[13,8,5,5,13,8,14,12,14,7],"530":[8,13,5,5,13,8,14,12,14,7],"532":[5,5,13,8,13,8,12,14,14,7],"536":[5,5,8,13,13,8,12,14,14,7],"545":[13,8,5,5,8,13,14,12,14,7],"546":[8,13,5,5,8,13,14,12,14,7],"548":[5,5,13,8,8,13,12,14,14,7],"552":[5,5,8,13,8,13,12,14,14,7],"560":[23,23,23,23,39,39,48,48,56,24],"580":[9,9,15,8,1,1,21,16,11,9],"584":[9,9,8,15,1,1,21,16,11,9],"592":[9,9,1,1,15,8,21,11,16,9],"608":[9,9,1,1,8,15,21,11,16,9],"641":[15,8,9,9,1,1,16,21,11,9],"642":[8,15,9,9,1,1,16,21,11,9],"656":[1,1,9,9,15,8,11,21,16,9],"672":[1,1,9,9,8,15,11,21,16,9],"769":[15,8,1,1,9,9,16,11,21,9],"770":[8,15,1,1,9,9,16,11,21,9],"772":[1,1,15,8,9,9,11,16,21,9],"776":[1,1,8,15,9,9,11,16,21,9],"1537":[58,44,35,35,35,35,80,72,72,28,28],"1538":[44,58,35,35,35,35,80,72,72,28,28],"1540":[35,35,58,44,35,35,72,80,72,28,28],"1544":[35,35,44,58,35,35,72,80,72,28,28],"1552":[35,35,35,35,58,44,72,72,80,28,28],"1568":[35,35,35,35,44,58,72,72,80,28,28],"1600":[6,6,4,4,4,4,13,9,9,6,6],"1664":[4,4,6,6,4,4,9,13,9,6,6],"1792":[4,4,4,4,6,6,9,9,13,6,6]}},"D":{"extensions":{"7":[6,6,6,3,7,6,6,6],"11":[6,6,3,6,7,6,6,6],"13":[6,3,6,6,6,7,6,6],"14":[3,6,6,6,6,7,6,6],"28":[3,3,6,6,8,6,6,6],"35":[6,6,3,3,6,8,6,6],"193":[19,8,1,1,19,10,22,22],"194":[8,19,1,1,19,10,22,22],"196":[1,1,19,8,10,19,22,22],"200":[1,1,8,19,10,19,22,22],"259":[11,11,6,6,16,13,14,14,7],"261":[12,7,12,7,14,14,13,13,7],"262":[7,12,12,7,14,14,13,13,7],"265":[12,7,7,12,14,14,13,13,7],"266":[7,12,7,12,14,14,13,13,7],"268":[6,6,11,11,13,16,14,14,7],"276":[8,8,10,5,19,13,15,15,7],"280":[8,8,5,10,19,13,15,15,7],"289":[10,5,8,8,13,19,15,15,7],"290":[5,10,8,8,13,19,15,15,7],"304":[7,7,7,7,18,18,15,15,7],"448":[3,3,3,3,7,7,9,9,5],"769":[50,38,29,29,70,60,64,64,24,24],"770":[38,50,29,29,70,60,64,64,24,24],"772":[29,29,50,38,60,70,64,64,24,24],"776":[29,29,38,50,60,70,64,64,24,24],"784":[9,9,4,4,19,10,14,14,9,9],"800":[4,4,9,9,10,19,14,14,9,9]}},"E":{"extensions":{"56":[12,12,14,14,15,15,6],"67":[15,15,14,6,12,12,14],"76":[2,2,3,2,2,2,2],"131":[18,18,17,10,10,10,5,10],"140":[17,17,22,16,9,9,1,9],"176":[10,10,17,5,18,18,10,10],"196":[10,10,21,3,16,16,15,8],"200":[6,6,7,6,6,6,6,3],"388":[12,12,20,6,12,12,6,9,9],"392":[14,14,16,13,11,11,7,6,6],"448":[11,11,16,7,14,14,13,6,6]}},"E1":{"weights":[16,16,17,17,9,16,9]},"E2":{"weights":[9,9,10,10,9,9]},"P":{"weights":[52,52,105,79,135,89,135,79,105,52,52]},"Z":{"weights":[112,112,154,73,98,147,111,84,54,54]},"Y":{"weights":[30,30,27,42,19,42,30,30,19]},"C":{"weights":[5,3,5,3,5,3,5,3,5,3]}}''')
def charge(G,w):
    n=len(G)
    N=1<<len(w)
    c=[sum(a if x>>i&1 else -a for i,a in enumerate(w))
       -sum(int(x&g==g)-int(x&g==0) for g in G) for x in range(N)]
    OR={0:{0}}
    for s in range(1,1<<n):
        j=(s&-s).bit_length()-1
        xs=OR[s^(1<<j)]
        OR[s]=xs|{G[j]|x for x in xs}
    def projections(i,z):
        for s in range(1<<n):
            if s>>i&1: continue
            Qs={z|x for x in OR[s]}
            yield (factorial(s.bit_count())*factorial(n-1-s.bit_count())
                   * sum(max(0,c[y]) for y in Qs))
    nums=[max(sum(projections(i,z)) for z in range(N) if z&g==g)
          for i,g in enumerate(G)]
    return tuple(1+Q(k,factorial(n)) for k in nums)



def parse(s):
    return tuple(frozenset(int(c,16)-1 for c in u) for u in s.split())
def Gmask(G):
    return tuple(sum(1<<v for v in e) for e in G)
def condition(G):
    for v in set().union(*G):
        P=[e-{v} for e in G if v in e]
        if len(P)>3:return False
        if len(P)==3 and not(set.intersection(set(P[0]),*P[1:])
                             or all(not(x&y) for x,y in combinations(P,2))):
            return False
    return True
def collapse(G,w):
    eq={}
    assert sorted(set().union(*G))==list(range(len(w)))
    for i in range(len(w)):
        t=tuple(j for j,e in enumerate(G) if i in e)
        eq.setdefault(t,[]).append(i)
    assert len(eq)>=2 and all(len(u)<=2 and len({w[i] for i in u})==1
                              for u in eq.values())
    E=tuple(tuple(i for i,h in enumerate(eq) if j in h) for j in range(len(G)))
    s=tuple(map(len,eq.values()))
    vw=tuple(w[a[0]] for a in eq.values())
    assert all(len(set(x)&set(y))<=1 for x,y in combinations(E,2))
    return E,s,vw
def check(G,w):
    assert condition(G) and all(z>0 for z in w)
    E,s,vw=collapse(G,w)
    ds=[sum(i in e for e in E) for i in range(len(s))]
    caps=[]
    for i in range(len(s)):
        b=Q(0)
        for e in E:
            if i not in e:continue
            P=[vw[j] for j in e if j!=i for _ in range(s[j])]
            b+=min(Q(sum(U),(1<<k)-1) for k in range(1,len(P)+1)
                   for U in combinations(P,k))/s[i]
        caps.append(b)
    theta=min(c/v for c,v in zip(caps,vw))
    rho=max(Q(a,b) for a,b in zip(ds,vw))
    assert theta>1
    z=ceil(rho*theta/(theta-1))
    C=charge(Gmask(G),tuple(x*z for x in w))
    return max(ceil(49*r) for r in C),theta,z,max(C)
def enum_extensions(G):
    n=max(max(e) for e in G)+1
    for e in combinations(range(n+2),3):
        if e[0]>=n or (n+1 in e and n not in e) or frozenset(e) in G:continue
        yield frozenset(e)
def verify_extensions():
    f=0;mx=(0,); row=[]
    for name,S in RAW.items():
        G=parse(S)
        desired=DATA[name]
        if 'degree' in desired:
            assert not condition(G)
            continue
        assert condition(G)
        if 'weights' in desired:
            T,t,z,c=check(G,tuple(desired['weights']))
            mx=max(mx,(T,name,'bare',str(t),z,str(c)))
            print(name,'bare strict, T =',T)
            f+=1
        else:
            seen=set(); excluded=0; bb=0
            for e in enum_extensions(G):
                H=G+(e,)
                if not condition(H):
                    excluded+=1
                    continue
                m=str(sum(1<<i for i in e))
                seen.add(m)
                T,t,z,c=check(H,tuple(desired['extensions'][m]))
                bb=max(bb,T)
                mx=max(mx,(T,name,m,str(t),z,str(c)))
                f+=1
            row.append((name,len(seen),excluded))
            assert seen==set(desired['extensions'])
            print(name,'allowed / excluded extensions',len(seen),excluded,'largest T',bb)
    assert row==[('M2',7,15),('M5',41,19),('X',74,51),('D',28,60),('E',11,48)]
    assert f==170 and mx[0]==562569
    print('strict witnesses',f,'max T, name, edge, theta, multiplier, repair',mx)
    return mx
def motif_shift(G,P):
    if len(G) not in (2,3,4) or P.bit_count()!=2*len(G):return False
    K=[(i,j,(x&y).bit_count()) for (i,x),(j,y) in combinations(enumerate(G),2) if x&y]
    dv=[sum(i in (x,y) for x,y,_ in K) for i in range(len(G))]
    if len(K)!=len(G)-1 or min(dv)!=1 or max(dv)>2:return False
    e=[(i,j) for i,j,k in K if k==2]
    if len(e)!=1 or min(dv[e[0][0]],dv[e[0][1]])!=1:return False
    Seen={0}
    for _ in G:Seen|={y if x in Seen else x for x,y,k in K if x in Seen or y in Seen}
    return len(Seen)==len(G)
def nested():
    EXC={
        'P1':'123','P2':'123 345','P3':'123 345 567','P4':'123 345 567 789',
        'D2':'123 124','D3':'123 124 356','D4':'123 124 356 678',
    }
    EXC.update({k:RAW[k] for k in ('M2','M5','X','D','E')})
    comparisons=0; p9=[]
    for name,view in EXC.items():
        G=Gmask(parse(view))
        FULL=0
        for e in G:FULL|=e
        if FULL.bit_count()==9:p9.append(name)
        valid=[]
        for n in (2,3,4):
            for Y in combinations(G,n):
                P=0
                for e in Y:P|=e
                if motif_shift(Y,P):valid.append((P,frozenset(Y)))
        for P,M in valid:
            for Q8,K in valid:
                if P&Q8==P:
                    assert M<=K,(name,P,Q8,M,K)
                    comparisons+=1
        print(name,'tight support masks',sorted(p for p,m in valid))
    assert p9==['P4','X']
    assert all(all((a&b).bit_count()<=1 for a,b in combinations(Gmask(parse(EXC[n])),2)) for n in p9)
    print('nested support/edge checks',comparisons,'nine-point types',p9)
if __name__=='__main__':
    verify_extensions()
    nested()
