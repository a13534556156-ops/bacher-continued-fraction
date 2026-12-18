#!/usr/bin/env python3
"""TV #337: verify repaired defect and local occurrence bounds using integers."""
from itertools import permutations, product
from fractions import Fraction as Q
from math import factorial, ceil
PATTERNS = [
("R1",(11,13,14),(2,2,2,3)),
("R2",(19,22,25),(3,3,2,2,4)),
("R3",(35,38,56),(9,15,11,9,9,19)),
("1",(7,11,28),(4,4,5,5,3)),
("2",(7,25,50,196),(5,5,3,3,5,3,1,1)),
("3",(7,25,50,100),(2,2,2,1,2,2,1)),
("4",(7,25,26,100),(6,6,4,5,5,1,1)),
("5",(7,25,44,50),(1,1,1,1,1,1)),
("6",(7,11,52,88),(4,4,5,5,5,3,3)),
("7",(7,11,52,56),(4,4,5,5,4,4)),
("8",(7,56,67,140,304),(14,14,20,20,14,14,9,13,9)),
("9",(7,35,76,152,304),(4,4,5,5,5,5,3,3,3)),
("10",(7,35,76,152,784),(24,24,34,33,25,15,22,19,12,12)),
]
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
def repair():
    thresholds=[]
    for name,G,w in PATTERNS:
        C=charge(G,w)
        r=max(C)
        thresholds.append(r)
        print(name,'individual',[str(z) for z in C], 'max',str(r),flush=True)
    return max(thresholds)
COMMON = [
    ("pair star", (7,11,19), (3,3,2,2,2)),
    ("matching star", (7,25,97), (2,1,1,1,1,1,1)),
    ("claw", (7,25,98,388), (2,2,2,1,1,1,1,1,1)),
    ("adjacent doubles", (7,28,35,88), (3,3,4,3,3,2,2)),
]
def saturation():
    from math import gcd
    copies=[]
    for name,G,w in COMMON:
        W=sum(w)
        d=gcd(W,*(2*x for x in w))
        r=ceil(Q(W*((1<<len(w))-1),d))
        copies.append(r-1)
        print(name,"cutoff",r,"deletion budget",r-1)
    assert copies == [185,507,3065,1269]
    return copies

def count(copies):
    pair_star, matching_star, claw, double = copies
    cases=[]
    for d0,d1,d2,t0,t1,t2 in product(range(3),repeat=6):
        ds=(d0,d1,d2);ts=(t0,t1,t2)
        if any(ts[i]+sum(ds[j] for j in range(3) if j!=i)>2 for i in range(3)):continue
        V=claw*t0*t1*t2 + double*sum(d*t for d,t in zip(ds,ts))
        cases.append((V,ds,ts))
    maximum=max(x[0] for x in cases)
    assert maximum==24520
    print('local cases',len(cases),'max',maximum, 'max profiles',[x[1:] for x in cases if x[0]==maximum])
    return maximum+max(pair_star,matching_star)
def tiny_repair_control():
    """All UC B on a 3-cube; check row assignment under every order."""
    G=(1,2,4)
    c=(4,-6,5,2,-3,4,7,9)  # Arbitrary signed costs.
    tested=0
    for mask in range(1<<8):
        B={x for x in range(8) if mask>>x&1}
        if any(x|y not in B for x in B for y in B):continue
        BH={x|y for x in B for y in range(8)}
        new=BH-B
        exact=sum(max(0,c[y]) for y in new)
        for order in permutations(G):
            budget=0
            for i,g in enumerate(order):
                for x in B:
                    z=x|g
                    if z in B:continue
                    Z={z}
                    for h in order[i+1:]:Z|={a|h for a in Z}
                    budget+=sum(max(0,c[y]) for y in Z)
            assert exact<=budget
            tested+=1
    assert tested==732
    assert len({0|g for g in G})==3 and len(set(range(8))-{0})==7
    print('arbitrary signed repair controls',tested)
if __name__=='__main__':
    tiny_repair_control()
    R=repair()
    L=max(ceil(49*R),49*29)-1
    D=8*L+32
    assert R==839 and L==41110 and D==328912
    spread=count(saturation())
    assert spread==25027
    C=Q(7*D,12)+48+spread
    assert C==Q(650821,3)
    print('MAX',R,'L',L,'D',D,'matching cuts',spread,'final C',C,'ceil(C)',ceil(C))
    plain=12*D+48+spread
    old_D=8*11289599+32
    old_plain=12*old_D+48+432*12288
    old_long=Q(7*old_D,12)+48+432*12288
    assert plain==3972019 and old_plain==1089110352 and old_long==57993278
    print('without Long',plain,'previous without/with Long',old_plain,old_long)
    print('improvement vs Faviel+Long factor',old_long/C)

