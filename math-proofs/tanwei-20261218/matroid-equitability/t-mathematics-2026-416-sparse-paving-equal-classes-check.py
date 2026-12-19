"""Tanwei #416, Python 3 stdlib exact checker. No input files."""
import itertools as it
import random
from collections import Counter, deque

def stable_families(n,r):
    E=[frozenset(x) for x in it.combinations(range(n),r)]
    ban=[sum(1<<j for j,Y in enumerate(E) if len(X&Y)>=r-1) for X in E]
    def rec(left,chosen):
        if not left:yield frozenset(chosen);return
        z=left&-left;i=z.bit_length()-1
        yield from rec(left^z,chosen)
        yield from rec(left&~ban[i],chosen+[E[i]])
    return E,rec((1<<len(E))-1,[])

def intparts(n,minpart=1):
    if not n: yield ();return
    for x in range(minpart,n+1):
        for tail in intparts(n-x,x):yield (x,)+tail

def classes(sizes):
    out=[];a=0
    for t in sizes:out.append(frozenset(range(a,a+t)));a+=t
    return out

def exact2_check(r):
    E, HH=stable_families(2*r,r);U=frozenset(range(2*r))
    cases=[]
    for u in range(2*r+1):
        for ns in intparts(2*r-u):
            C=classes(ns)
            good=[X for X in E if all(len(S)//2<=len(X&S)<=(len(S)+1)//2 for S in C)]
            P=[sorted(S) for S in C if len(S)==2]
            par=None
            if all(len(S)<=2 for S in C) and len(P)>=r-1 and r%2:
                if len(P)==r-1:P.append(sorted(U-set().union(*map(set,P))))
                par=[frozenset(frozenset(p[z] for p,z in zip(P,v))
                               for v in it.product(range(2),repeat=r) if sum(v)%2==e)
                     for e in (0,1)]
            cases.append((C,good,par))
    count=bad=0
    for H in HH:
        for C,G,par in cases:
            exact=any(X not in H and U-X not in H for X in G)
            obstruction=par is not None and any(Q<=H for Q in par)
            assert exact!=obstruction
            assert any(X not in H and U-X not in H and
                       all(abs(2*len(X&S)-len(S))<=2 for S in C) for X in E)
            count+=1;bad+=obstruction
    return count,bad

def triple_top_layouts():
    edges=[frozenset((i,j)) for i,j in it.combinations(range(6),2) if i//2!=j//2]
    matchings=[frozenset(x) for p in range(4) for x in it.combinations(edges,p)
               if len(set().union(*x))==2*p]
    layouts=[m for m in it.permutations(edges,3) if len(set().union(*m))==6]
    assert len(matchings)==51 and len(layouts)==48
    bits=[[sum(1<<i for i,M in enumerate(layouts) if M[j] not in H) for H in matchings]
          for j in range(3)]
    assert all(x&y&z for x,y,z in it.product(*bits))
    return len(matchings)**3

def triple_star_layouts():
    P=list(it.permutations(range(3)))
    layouts=list(it.product(P,repeat=2))
    bits=[[sum(1<<i for i,(a,b) in enumerate(layouts) if b[j]!=H[a[j]]) for H in P]
          for j in range(3)]
    assert all(x&y&z for x,y,z in it.product(*bits))
    return len(P)**3

def odd_query(r,is_bad):
    allbits=(1<<r)-1
    first=[is_bad(0),is_bad(allbits)]
    if not any(first):return 0
    start=0 if first[0] else allbits
    visited={start};Q=deque([start])
    while Q:
        x=Q.popleft()
        for j in range(r):
            y=x^allbits^(1<<j)
            if y in visited:continue
            visited.add(y)
            if not is_bad(y):return y
            Q.append(y)
    return None

def query_check():
    answer=[]
    for r in (3,5,7,9):
        max_q=0;tally=0
        for parity in (0,1):
            P={i for i in range(1<<r) if i.bit_count()%2==parity}
            for z in [None]+sorted(P):
                H=P-{z};calls=[]
                def is_bad(x):calls.append(x);return x in H
                found=odd_query(r,is_bad)
                if z is None:assert found is None
                else:assert found not in H and found^((1<<r)-1) not in H
                assert len(calls)==len(set(calls)) and len(calls)<=(1<<(r-1))+1
                max_q=max(max_q,len(calls));tally+=1
        answer.append((r,tally,max_q))
    return answer

def cyclic(C,k):
    P=[set() for _ in range(k)]
    for i,e in enumerate(e for S in C for e in sorted(S)):
        P[i%k].add(e)
    assert all(len(A)==len(P[0]) for A in P)
    return P

def exchange(P,i,j,x,y):
    P[i].remove(x);P[i].add(y);P[j].remove(y);P[j].add(x)

def solve(C,k,is_bad,P=None):
    if P is None:P=cyclic(C,k)
    else:P=[set(A) for A in P]
    n=sum(map(len,C));r=n//k
    col={e:i for i,S in enumerate(C) for e in S}
    def check(P):
        assert len(set().union(*P))==n and all(len(A)==r for A in P)
        assert all(len(S)//k<=len(A&S)<=(len(S)+k-1)//k for S in C for A in P)
    def bads():return [i for i,A in enumerate(P) if is_bad(i,A)]
    def sharedswap(i,j):
        shared=next(((x,y) for x,y in it.product(sorted(P[i]),sorted(P[j]))
                     if col[x]==col[y]),None)
        if shared:return shared
        return min(P[i]),min(P[j])
    def tworepair(i,j,candidates):
        for x,y in candidates:
            exchange(P,i,j,x,y)
            if not is_bad(i,P[i]) and not is_bad(j,P[j]):return
            exchange(P,i,j,y,x)
        raise AssertionError("two-choice repair failed")
    check(P)
    initial=[set(A) for A in P];moved=0;z=bads()
    while len(z)>1:
        i,j=z[:2];exchange(P,i,j,*sharedswap(i,j));moved+=2;z=bads()
    mode="none" if not z else None
    if z:
        a=z[0]
        if any(len(S)>k for S in C):
            S=next(S for S in C if len(S)>k)
            j=next(i for i,A in enumerate(P) if len(A&S)>1 and i!=a) if len(P[a]&S)==1 else ((a+1)%k)
            tworepair(a,j,it.product(sorted(P[a]&S),sorted(P[j]&S)))
            mode="big";moved+=2
        else:
            S=[{col[e] for e in A} for A in P]
            far=[(i,j) for i,j in it.combinations(range(k),2) if len(S[i]-S[j])>=2]
            if far:
                near=next(((a,j) for j in range(k) if len(S[a]-S[j])>=2),None)
                if near is None:
                    i,j=far[0]
                    exchange(P,a,i,*sharedswap(a,i));moved+=2
                    assert not is_bad(a,P[a]);a=i
                    near=(i,j)
                i,j=near
                if is_bad(i,P[i]):
                    tworepair(i,j,((x,y) for x,y in it.product(sorted(P[i]),sorted(P[j]))
                                   if col[x] not in S[j] and col[y] not in S[i]))
                    moved+=2
                mode="far"
            else:
                common=set.intersection(*S)
                if len(common)>=r-1:
                    g=sorted(common)[:r-1]
                    G=[C[i] for i in g]
                    G.append(frozenset(range(n))-set().union(*G))
                    Z=[a]+[i for i in range(k) if i!=a][:2]
                    U,V=[sorted(set().union(*(P[i]&T for i in Z))) for T in G[:2]]
                    assert len(U)==len(V)==3
                    W=[P[i]-set(U)-set(V) for i in Z]
                    found=False
                    for Q,R in it.product(it.permutations(U),it.permutations(V)):
                        test=[w|{x,y} for w,x,y in zip(W,Q,R)]
                        if not any(is_bad(i,A) for i,A in zip(Z,test)):
                            for i,A in zip(Z,test):P[i]=A
                            found=True;break
                    assert found;mode="star";moved+=6
                else:
                    U=set.union(*S)
                    assert len(U)==r+1
                    missing=[next(iter(U-s)) for s in S]
                    x=next(i for i in range(k) if missing[i]!=missing[a])
                    y=next(i for i in range(k) if missing[i] not in (missing[a],missing[x]))
                    Z=[a,x,y];L={missing[i] for i in Z}
                    P0=[{e for e in P[i] if col[e] not in L} for i in Z]
                    W=sorted(set().union(*(P[i]-B for i,B in zip(Z,P0))))
                    assert len(W)==6
                    found=False
                    for v in it.permutations(W):
                        if any(col[v[j]]==col[v[j+1]] for j in (0,2,4)):continue
                        test=[A|set(v[2*j:2*j+2]) for j,A in enumerate(P0)]
                        if not any(is_bad(i,A) for i,A in zip(Z,test)):
                            for i,A in zip(Z,test):P[i]=A
                            found=True;break
                    assert found;mode="top";moved+=6
    check(P);assert not bads() and moved<=k+5
    assert sum(len(A-B) for A,B in zip(initial,P))<=moved
    return P,mode

def standard_checks():
    rng=random.Random(416)
    cases=[(3,(4,4,4)),(3,(3,3,3)),(3,(2,2,2)),
           (3,(1,1,1,1,1,1,1,1,1)),(5,(4,4,4,3)),(7,(6,6,5,4)),
           (4,(4,4,4,4)),(4,(3,3,3,3)),(4,(5,3,2,2)),(6,(7,6,5,4,2))]
    out=Counter();mixed=Counter()
    for k,ns in cases:
        C=classes(ns);n=sum(ns);r=n//k
        for trial in range(100):
            P=cyclic(C,k)
            for S in C:
                p=sorted(S);q=p[:];rng.shuffle(q)
                f=dict(zip(p,q));P=[(A-S)|{f[e] for e in A&S} for A in P]
            c=sum(P[0])%n
            if trial%3==0:
                H=[frozenset(P[0])]
                for j in range(30):
                    A=frozenset(rng.sample(range(n),r))
                    if all(len(A&B)<r-1 for B in H):H.append(A)
                H=set(H)
                def is_bad(i,A):return frozenset(A) in H
            else:
                def is_bad(i,A):return sum(A)%n==c
            _,mode=solve(C,k,is_bad,P)
            out[mode]+=1
            cc=[sum(A)%n if rng.randrange(2) else rng.randrange(n) for A in P]
            cc[0]=sum(P[0])%n
            _,mode=solve(C,k,lambda i,A:sum(A)%n==cc[i],P)
            mixed[mode]+=1
    return dict(out),dict(mixed)

if __name__=="__main__":
    print("top fiber exhaustive:", triple_top_layouts())
    print("star fiber exhaustive:", triple_star_layouts())
    for r in (2,3):print("two-basis exhaustive",r,exact2_check(r))
    print("odd rank oracle traces:",query_check())
    print("multigroup room replays:",standard_checks())
