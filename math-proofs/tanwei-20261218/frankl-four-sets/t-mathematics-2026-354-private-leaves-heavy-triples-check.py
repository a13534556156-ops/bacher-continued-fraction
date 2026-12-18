#!/usr/bin/env python3
"""TV #354: weights for private-leaf lifts and residual ranked repair, exact."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import ceil
import json

RAW={'M1':'123 124 134','M2':'123 124 125','M3':'123 134 145','M4':'123 134 156','M5':'123 145 167',
'T1':'123 124 345','T2':'123 345 156','X':'127 348 569 789','D':'125 346 578 678','E':'123 124 356 567',
'4':'135 237 458 678','E1':'123 124 356 467','E2':'123 124 356 456',
'P':'123 345 567 789 9ab','Z':'123 124 356 678 79a','Y':'124 346 578 678 129','C':'123 345 567 789 19a'}
WEIGHTS=json.loads(r'''{"4":[[["1"],["2"],["3"],["4"],["5"],["6"],["7"],["8"]],[[0,2,4],[1,2,6],[3,4,7],[5,6,7]],[15,15,21,15,24,15,24,21],[15,13,12,15,8,12,15,12,8,15,12,13],[7,7,7,7]],"M1":[[["1"],["2"],["3"],["4"]],[[0,1,2],[0,1,3],[0,2,3]],[2,2,2,2],[0,1,1,1,1,1,1,1,1],[5,5,5]],"M2":[[["1","2"],["3"],["4"],["5"]],[[0,1],[0,2],[0,3]],[3,2,2,2],[1,2,1,2,1,2],[7,7,7]],"M5":[[["1"],["2","3"],["4","5"],["6","7"]],[[0,1],[0,2],[0,3]],[6,3,3,3],[2,3,2,3,2,3],[7,7,7]],"T1":[[["1","2"],["3"],["4"],["5"]],[[0,1],[0,2],[1,2,3]],[12,18,18,12],[3,8,9,8,10,10,12],[6,6,7]],"T2":[[["1"],["2"],["3"],["4"],["5"],["6"]],[[0,1,2],[2,3,4],[0,4,5]],[9,6,9,6,9,6],[5,6,4,5,6,5,4,4,6],[7,7,7]],"X":[[["1","2"],["3","4"],["5","6"],["7"],["8"],["9"]],[[0,3],[1,4],[2,5],[3,4,5]],[3,3,3,6,6,6],[3,2,3,2,3,2,4,4,4],[7,7,7,7]],"D":[[["1","2"],["3","4"],["5"],["6"],["7","8"]],[[0,2],[1,3],[2,4],[3,4]],[3,3,6,6,6],[3,2,3,2,4,3,4,3],[7,7,7,7]],"E":[[["1","2"],["3"],["4"],["5","6"],["7"]],[[0,1],[0,2],[1,3],[3,4]],[3,4,2,3,2],[2,2,1,2,2,2,1,2],[6,7,6,7]],"E1":[[["1","2"],["3"],["4"],["5"],["6"],["7"]],[[0,1],[0,2],[1,3,4],[2,4,5]],[30,42,42,30,48,30],[21,16,9,20,26,30,24,22,24,30],[6,6,7,7]],"E2":[[["1","2"],["3"],["4"],["5","6"]],[[0,1],[0,2],[1,3],[2,3]],[6,6,6,6],[3,2,3,2,4,3,4,3],[5,5,7,7]],"P":[[["1","2"],["3"],["4"],["5"],["6"],["7"],["8"],["9"],["a","b"]],[[0,1],[1,2,3],[3,4,5],[5,6,7],[7,8]],[6,12,9,15,9,15,9,12,6],[6,4,8,9,7,8,9,8,7,9,8,4,6],[7,7,7,7,7]],"Z":[[["1","2"],["3"],["4"],["5"],["6"],["7"],["8"],["9","a"]],[[0,1],[0,2],[1,3,4],[4,5,6],[5,7]],[36,57,24,39,60,48,36,24],[24,24,12,24,33,39,32,28,32,36,16,24],[6,7,7,7,7]],"Y":[[["1","2"],["3"],["4"],["5"],["6"],["7","8"],["9"]],[[0,2],[1,2,4],[3,5],[4,5],[0,6]],[3,2,4,2,4,3,2],[2,2,2,2,2,2,1,2,2,1,2],[6,6,7,6,7]],"C":[[["1"],["2"],["3"],["4"],["5"],["6"],["7"],["8"],["9"],["a"]],[[0,1,2],[2,3,4],[4,5,6],[6,7,8],[0,8,9]],[9,6,9,6,9,6,9,6,9,6],[5,6,5,4,6,4,5,6,4,5,6,5,4,4,6],[7,7,7,7,7]]}''')

def subsets(T):
    M=T
    while True:
        yield M
        if not M:return
        M=(M-1)&T

def audit_pattern(key,data):
    B,E,ws,A,claimed=data
    V=sorted(v for b in B for v in b)
    n=len(V); full=(1<<n)-1
    code={v:1<<i for i,v in enumerate(V)}
    BB=[sum(code[v] for v in b) for b in B]
    EE=[sum(BB[i] for i in e) for e in E]
    assert {sum(code[v] for v in t) for t in RAW[key].split()}==set(EE)
    w=[next(ws[i] for i in range(len(B)) if v in B[i]) for v in V]
    def ww(W):
        return sum(a for i,a in enumerate(w) if W>>i&1)
    j=0; P=[]
    for e in E:
        m=len(e);P.append(dict(zip(e,A[j:j+m])));j+=m
    assert j==len(A) and min(ws)>0 and min(A)>=0
    assert all(sum(P[j].get(i,0) for j in range(len(EE)))==v for i,v in enumerate(ws))
    n1=n2=0
    for i,Bi in enumerate(BB):
        J=[j for j,e in enumerate(E) if i in e]
        for U in subsets(full^Bi):
            pay=len(B[i])*sum(P[j][i]*((1<<(U&EE[j]).bit_count())-1) for j in J)
            assert pay<=ww(U)
            n1+=1
    # #353 pair reduction, brute-check all U because the support is tiny.
    for i,h in combinations(range(len(B)),2):
        K=(BB[i]&-BB[i])+(BB[h]&-BB[h])
        J=[j for j,e in enumerate(E) if i in e and h in e]
        if not J:continue
        for W0 in subsets(full^K):
            U=K|W0
            pay=sum((P[j][i]+P[j][h])*(1<<((U&EE[j]).bit_count()-2)) for j in J)
            assert pay<=ww(U)
            n2+=1
    ms=[]
    for j,F in enumerate(EE):
        assert F.bit_count()==3
        mu=min(Q(ww(U),(1<<U.bit_count())-1) for U in subsets(F) if U)
        lam=4*max(P[j].values())
        ms.append(ceil(lam/mu))
        assert 7*mu>=lam
    assert ms==claimed
    return n1,n2,n,n-3+sum(ms)

def repair(G,w,p):
    n=len(w); orders=list(permutations(range(len(G))))
    assert len(orders)==len(p) and min(p)>=0 and sum(p)==1
    c=[sum(a if x>>i&1 else -a for i,a in enumerate(w))
       -sum(int(x&g==g)-int(x&g==0) for g in G)
       for x in range(1<<n)]
    ret=[]
    for i,g in enumerate(G):
        S=[]
        for z in range(1<<n):
            if z&g!=g:continue
            out=0
            for prob,order in zip(p,orders):
                T={z}
                for j in order[order.index(i)+1:]:
                    T|={x|G[j] for x in T}
                out+=prob*sum(max(0,c[x]) for x in T)
            S.append(out)
        ret.append(1+max(S))
    return tuple(ret)

def caps():
    W2=repair((19,22,25),(3,3,2,2,4),[Q(1,6)]*6)
    assert max(W2)==Q(53,3)
    G3=(35,38,56);w=(9,15,11,9,9,19)
    # Symmetrization preserves the inherited signed inequality.
    P=(2,1,0,3,4,5)
    assert {sum(1<<P[i] for i in range(6) if g>>i&1) for g in G3}==set(G3)
    ws=[Q(w[i]+w[P[i]],2) for i in range(6)]
    W3=repair(G3,ws,[Q(a,1000) for a in (373,0,183,0,0,444)])
    assert W3==(Q(106933,1000),Q(107031,1000),Q(26759,250))
    T=max(ceil(49*max(W2)),ceil(49*max(W3)),43)
    L=T-1;D=8*L
    C=Q(7*D,12)+24
    assert (T,L,D,C)==(5245,5244,41952,24496)
    print('residual charges',W2,W3)
    print('heavy cutoff / light maximum pair degree / packing deletion coefficient',T,D,C)
    print('without Long capacity use',12*D+24)

if __name__=='__main__':
    R=[(k,*audit_pattern(k,W)) for k,W in WEIGHTS.items()]
    assert len(R)==15 and set(RAW)-set(WEIGHTS)=={'M3','M4'}
    print('positive old weights',len(R),'condition I/II checked',
          sum(x[1] for x in R),sum(x[2] for x in R))
    print('largest old supports and individual complete-leaf sufficiencies',
          max(x[3] for x in R),max(x[4] for x in R))
    caps()
