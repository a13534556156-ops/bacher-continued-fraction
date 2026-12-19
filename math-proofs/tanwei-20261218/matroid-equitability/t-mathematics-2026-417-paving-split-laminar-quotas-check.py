"""Tanwei #417, stdlib replay for split matroid laminar discrepancy."""
from collections import deque,Counter
from itertools import combinations,product
import random

def circulation(n,arcs):
    G=[[] for _ in range(n+2)];ss,tt=n,n+1;d=[0]*n
    def add(i,j,c):
        a=[j,c,len(G[j])];b=[i,0,len(G[i])]
        G[i].append(a);G[j].append(b);return a
    edges=[]
    for i,j,l,u in arcs:
        assert 0<=l<=u
        d[i]-=l;d[j]+=l
        a=add(i,j,u-l);edges.append((u,a))
    need=0
    for i,x in enumerate(d):
        if x>0:add(ss,i,x);need+=x
        if x<0:add(i,tt,-x)
    while need:
        p={ss:None};q=deque([ss])
        while q and tt not in p:
            i=q.popleft()
            for a in G[i]:
                j,c,_=a
                if c and j not in p:p[j]=(i,a);q.append(j)
        assert tt in p
        c=need;j=tt
        while j!=ss:i,a=p[j];c=min(c,a[1]);j=i
        j=tt
        while j!=ss:
            i,a=p[j];a[1]-=c;G[j][a[2]][1]+=c;j=i
        need-=c
    return [u-a[1] for u,a in edges]

def ff(v,k):return v//k,(v+k-1)//k

def parents(E,F):
    f={frozenset(S&E) for S in F if S&E}|{E}|{frozenset([e]) for e in E}
    f=sorted(f,key=lambda x:(len(x),sorted(x)))
    p={i:next(j for j in range(i+1,len(f)) if A<f[j]) for i,A in enumerate(f[:-1])}
    return f,p

def flow_balanced(U,k,X,Y):
    E=frozenset(U);out=[]
    for h in range(k,0,-1):
        a,p=parents(E,X);b,q=parents(E,Y);n=len(a);m=len(b)
        arcs=[(i,j,*ff(len(a[j]),h)) for j,i in p.items()]
        arcs.extend((n+j,n+i,*ff(len(b[j]),h)) for j,i in q.items())
        arcs.append((n+m-1,n-1,*ff(len(E),h)))
        link=[]
        for e in sorted(E):
            S=frozenset([e]);i=a.index(S);j=b.index(S)
            link.append((e,len(arcs)));arcs.append((i,n+j,0,1))
        f=circulation(n+m,arcs)
        A={e for e,l in link if f[l]}
        out.append(A);E-=A
    assert not E
    for S in list(X)+list(Y):
        lo,hi=ff(len(S),k);assert all(lo<=len(A&S)<=hi for A in out)
    return out

def safe_matching(X,Y,L):
    E=X|Y;assert not X&Y
    if not E:return []
    a,p=parents(frozenset(E),L);sub=[[] for _ in a]
    for j,i in p.items():sub[i].append(j)
    un=[];pairs=[]
    for i,S in enumerate(a):
        if len(S)==1:
            x=next(iter(S));un.append(([x],[]) if x in X else ([],[x]))
        else:
            A=sum((un[j][0] for j in sub[i]),[]); B=sum((un[j][1] for j in sub[i]),[])
            z=min(len(A),len(B));pairs.extend(zip(A[:z],B[:z]));un.append((A[z:],B[z:]))
    assert un[-1]==([],[])
    assert len(pairs)==len(X)
    for S in L:
        a0=sum(x in S and y not in S for x,y in pairs)
        b0=sum(y in S and x not in S for x,y in pairs)
        assert min(a0,b0)==0
        assert a0+b0==abs(len(X&S)-len(Y&S))
    return pairs

def repair(U,k,L,HH,P):
    P=[set(A) for A in P];r=len(U)//k
    def vol(A):
        bad=[(i,len(A&H)-s) for i,(H,s) in enumerate(HH) if len(A&H)>s]
        assert len(bad)<=1
        return (-1,0) if not bad else bad[0]
    def step(i,j,ab):
        X,Y=P[i],P[j];a={x for x,y in ab};b={y for x,y in ab}
        P[i]=X-a|b;P[j]=Y-b|a
    def both(i,j,S,T):
        H=HH[S][0];K=HH[T][0]
        q=[(x,y) for x,y in safe_matching(P[i],P[j],L) if x in H-K and y in K-H]
        assert len(q)>=2
        step(i,j,q[:1])
    def check_q():
        assert all(len(A)==r for A in P) and set().union(*P)==U
        assert all(ff(len(S),k)[0]<=len(A&S)<=ff(len(S),k)[1] for A in P for S in L)
    check_q()
    start=sum(vol(A)[1] for A in P);tally=Counter()
    while True:
        V=list(map(vol,P));phi=sum(j for s,j in V)
        if not phi:break
        if phi==1:
            i=next(i for i,(h,c) in enumerate(V) if c)
            H,s=HH[V[i][0]]
            j=next(j for j,A in enumerate(P) if len(A&H)<s)
            candidates=[(x,y) for x,y in product(sorted(P[i]&H),sorted(P[j]-H))
                        if not vol(P[j]-{y}|{x})[1]]
            assert candidates
            step(i,j,candidates[:1]);tally["last"]+=1
            assert all(not vol(A)[1] for A in P)
            break
        i=next(i for i,(h,c) in enumerate(V) if c);hid,t=V[i];H,s=HH[hid]
        jd=next((j for j,(h,c) in enumerate(V) if c and h!=hid),None)
        if jd is not None:
            both(i,jd,hid,V[jd][0]);tally["distinct"]+=1
        else:
            j=next(j for j,A in enumerate(P) if len(A&H)<s);Y=P[j]
            Q=[(a,b) for a,b in safe_matching(P[i],Y,L) if a in H and b not in H]
            d=s-len(Y&H);assert len(Q)>=t+d
            V2=[vol(Y-{b}|{a})[0] for a,b in Q]
            if -1 in V2:
                s=V2.index(-1);step(i,j,[Q[s]]);tally["safe"]+=1
            else:
                assert max(Counter(V2).values())*2<=d
                z=next((z for z,(h,c) in enumerate(V) if c and z!=i),None)
                if z is not None:
                    step(i,j,Q[:1]);both(z,j,hid,V2[0]);tally["transfer"]+=1
                else:
                    assert t>=2
                    w=next(w for w,u in enumerate(V2) if u!=V2[0])
                    step(i,j,[Q[0],Q[w]]);tally["double"]+=1
        check_q()
        assert sum(vol(A)[1] for A in P)<phi
    assert sum(tally.values())+tally["double"]+tally["transfer"]<=start
    return P,tally

def laminar_tree(items,rg):
    items=list(items);rg.shuffle(items);L=[]
    def go(v):
        if len(v)<=1:return
        L.append(set(v))
        j=rg.randint(1,len(v)-1);go(v[:j]);go(v[j:])
    go(items)
    return L

def trial():
    rg=random.Random(417);Z=Counter();cases=0
    for r,k in [(3,2),(3,3),(4,2),(5,3),(6,4),(8,4),(8,7)]:
        n=r*k;U=set(range(n))
        witness=[set(range(r*i,r*(i+1))) for i in range(k)]
        for t in range(40):
            A=laminar_tree(U,rg)
            PU=flow_balanced(U,k,A,A)
            HH=[]
            for i in range(30):
                p=rg.randint(1,r-1);H=set(rg.sample(range(n),rg.randint(p+1,min(k*p,n-1))))
                if all(len(W&H)<=p for W in witness) and all(len(H&G)<=p+s-r for G,s in HH):
                    HH.append((H,p))
            P,T=repair(U,k,A,HH,PU);Z.update(T);cases+=1
            assert all(abs(k*len(B&S)-len(S))<=2*k-1 for B in P for S in A)
    return cases,Z

def double_control():
    U=set(range(8));X=set(range(4));Y=U-X
    HH=[(X,2)]+[((Y-{4+j})|{j},3) for j in range(4)]
    assert all(len(H&G)<=s+t-4 for (H,s),(G,t) in combinations(HH,2))
    L=[{j,j+4} for j in range(4)]
    P,T=repair(U,2,L,HH,[X,Y])
    assert T["double"]==1 and sum(T.values())==1
    assert all(len(S&B)==1 for S in L for B in P)
    return [sorted(A) for A in P]

def split_flow_check():
    rg=random.Random(4179);ok=0
    for k in (2,3,5,7):
        for _ in range(25):
            R=[rg.randint(1,6) for j in range(6)]
            n=k*sum(R);U=set(range(n));q=list(range(n));rg.shuffle(q)
            C=[];a=0
            for r in R:C.append(set(q[a:a+k*r]));a+=k*r
            L=laminar_tree(U,rg)
            # Balance the one nonuniform part and the aggregate uniform part.
            idx=max(range(len(R)),key=R.__getitem__);S=C[idx];r=R[idx]
            T=[W&A for W in (S,U-S) for A in L]
            P=flow_balanced(U,k,T,C)
            assert all(len(A&C0)==r0 for A in P for C0,r0 in zip(C,R))
            # One nonuniform component, paving by a single hyperplane of size >r.
            h=r-1
            limit=h+(h>1)
            H=set(rg.sample(sorted(S),max(r,min(k*h,limit+1))))
            NP,Z=repair(S,k,[A&S for A in L],[(H,h)],[B&S for B in P])
            final=[(B-S)|A for B,A in zip(P,NP)]
            assert all(abs(k*len(A&L0)-len(L0))<=3*k-2 for A in final for L0 in L)
            ok+=1
    return ok


def transfer_control():
    r=4;k=4;U=set(range(r*k));P=[set(range(r*i,r*(i+1))) for i in range(k)]
    X,Y,Z,W=P
    H=X|Z|{4,12}
    HH=[(H,3)]+[((Y-{4+j})|{j},3) for j in (1,2,3)]
    L=[{j+4*i for i in range(k)} for j in range(r)]
    assert all(len(H&G)<=s+t-r for (H,s),(G,t) in combinations(HH,2))
    A,T=repair(U,k,L,HH,P);assert T["transfer"]==1
    return [sorted(B) for B in A]

def independent_summand_boundary():
    # This is not a counterexample to an improved theorem for split matroids:
    # the displayed permitted last move just invalidates a naive stitching proof.
    H={0,1,2,7};C={0,1,3,6};S=C|{9}
    initial=[{0,1,2,9},{3,4,5,10},{6,7,8,11}]
    assert [len((B&set(range(9)))&C) for B in initial]==[2,1,1]
    final=[{0,1,3,9},{2,4,5,10},{6,7,8,11}]
    assert all(not (B&set(range(9))<=H) and len(B&{9,10,11})==1 for B in final)
    assert 3*len(final[0]&S)-len(S)==7
    return "7/3"


def paving_last(U,P,HH,L,dual):
    """Control implementation: breadth-first final repair with depth bound 3."""
    def typ(A):
        A=(U-A) if dual else A
        q=[H for H in HH if A<=H]
        assert len(q)<=1
        return q[0] if q else None
    P0=tuple(map(frozenset,P));Q=deque([(P0,0)]);seen={P0}
    k=len(P)
    while Q:
        B,d=Q.popleft()
        if all(typ(A) is None for A in B):return B,d
        if d==3:continue
        for i,j in combinations(range(k),2):
            for x,y in product(sorted(B[i]),sorted(B[j])):
                A=B[i]-{x}|{y};C=B[j]-{y}|{x}
                if any(not ff(len(S),k)[0]<=len(A&S)<=ff(len(S),k)[1] or
                       not ff(len(S),k)[0]<=len(C&S)<=ff(len(S),k)[1] for S in L):
                    continue
                R=B[:i]+(A,)+B[i+1:j]+(C,)+B[j+1:]
                if R not in seen:seen.add(R);Q.append((R,d+1))
    raise AssertionError("final paving repair failed")

def paving_checks():
    rng=random.Random(4173); ans=Counter()
    for r,k in [(3,2),(3,3),(3,4),(4,2),(4,3)]:
        n=r*k;U=set(range(n));P=[set(range(r*i,r*(i+1))) for i in range(k)]
        for dual in (False,True):
            rho=(n-r) if dual else r
            for t in range(25):
                i=rng.randrange(k);A0=P[i];F=(U-A0) if dual else A0
                H=F|{rng.choice(sorted(U-F))}
                def comp(A):return (U-A) if dual else A
                HH=[H]
                for trial in range(25):
                    J=set(rng.sample(range(n),rng.randrange(rho,min(rho+3,n))))
                    if all(len(J&T)<=rho-2 for T in HH) and not any(comp(A)<=J for A in P):
                        HH.append(J)
                # This base packing simultaneously certifies all supply inequalities.
                outside=sorted(U-H)
                if not dual:
                    W=[set() for _ in P]
                    for j,e in enumerate(outside):W[j%k].add(e)
                    bag=deque(sorted(H))
                    for A in W:
                        while len(A)<r:A.add(bag.popleft())
                    if any(not all(not (A<=J) for J in HH) for A in W):continue
                else:
                    W=[set() for _ in P]
                    for j,e in enumerate(outside):W[j%k].add(e)
                    bag=deque(sorted(H))
                    for A in W:
                        while len(A)<r:A.add(bag.popleft())
                    if any(not all(not (U-A<=J) for J in HH) for A in W):continue
                # By construction P has one bad large support, unless H swallowed a second dual part.
                if sum(any(comp(A)<=J for J in HH) for A in P)!=1:continue
                L=[set() for _ in range(r)]
                for A in P:
                    a=sorted(A);rng.shuffle(a)
                    for j,e in enumerate(a):L[j].add(e)
                B,d=paving_last(U,P,HH,L,dual)
                assert all(all(len(A&S)==1 for S in L) for A in B)
                ans[(dual,d)]+=1
    return dict(ans)

def nonsparse_parity_boundary():
    r=5;U=frozenset(range(10))
    L=[{j,j+5} for j in range(r)]
    trans=[frozenset(j+5*v for j,v in enumerate(z))
           for z in product(range(2),repeat=r) if sum(z)%2==0]
    H=set().union(*L[:3]);HH=trans+[H]
    assert len(H)==6 and all(len(X&Y)<=r-2 for X,Y in combinations(HH,2))
    def good(A):return not any(A<=W for W in HH)
    assert all(not(good(A) and good(U-A)) for A in trans)
    A=trans[0];B=U-A
    x=next(iter(A&L[0]));y=next(iter(B&L[1]))
    A=A-{x}|{y};B=B-{y}|{x}
    assert good(A) and good(B)
    assert max(abs(len(A&S)-1) for S in L)==1
    return len(trans)


def forced_two_paving_moves():
    U=set(range(9));A={0,1,2};B={3,4,5};C={6,7,8}
    L=[{i,i+3,i+6} for i in range(3)]
    H=A|{6,7};HH=[H]+[(B-{i+3})|{i} for i in range(3)]
    assert all(len(X&Y)<=1 for X,Y in combinations(HH,2))
    R,d=paving_last(U,[A,B,C],HH,L,False)
    assert d==2
    return [sorted(X) for X in R]

if __name__=="__main__":
    print("final paving/copaving breadth-first controls",paving_checks())
    print("non-sparse parity countercontrol",nonsparse_parity_boundary())
    print("one-swap paving obstruction, two-swap witness",forced_two_paving_moves())
    print("explicit forced double switch",double_control())
    print("explicit transfer then repair",transfer_control())
    print("naive summand stitching discrepancy",independent_summand_boundary())
    print("elementary split random controls",trial())
    print("one nonuniform component laminar circulation controls",split_flow_check())
