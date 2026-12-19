#!/usr/bin/env python3
"""Tanwei #428 exact local replay. Python 3, standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from random import Random
from math import isqrt

def unique(rows, q):
    a = [list(map(F, r)) for r in rows]
    p = 0
    for j in range(q):
        i = next((i for i in range(p,len(a)) if a[i][j]), None)
        if i is None: return
        a[i], a[p] = a[p], a[i]
        z = a[p][j]
        a[p] = [v/z for v in a[p]]
        for i in range(len(a)):
            if i != p and a[i][j]:
                z = a[i][j]
                a[i] = [u-z*v for u,v in zip(a[i],a[p])]
        p += 1
    if any(r[-1] for r in a[p:]): return
    return tuple(r[-1] for r in a[:q])

def split_hr(density):
    n,d = len(density),len(density[0])
    p = [tuple([0]*d)]
    for a in density:
        p.append(tuple(u+v for u,v in zip(p[-1],a)))
    if not any(p[-1]): return ()
    for h in range(1,d+1):
        signs = [2*(-1)**i for i in range(h)]
        for loc in combinations_with_replacement(range(n),h):
            eq = [tuple(signs[j]*density[loc[j]][k] for j in range(h)) +
                  (-(-1)**h*p[n][k]-sum(signs[j]*p[loc[j]][k] for j in range(h)),)
                  for k in range(d)]
            if any(not any(r[:-1]) and r[-1] for r in eq): continue
            opts = []
            for i in range(h):
                row=tuple(int(i==j) for j in range(h))
                opts.extend([row+(0,), row+(1,)])
            for i in range(1,h):
                if loc[i]==loc[i-1]:
                    opts.append(tuple(int(i==j)-int(i-1==j) for j in range(h))+(0,))
            for k in range(h+1):
                found = None
                for add in combinations(opts,k):
                    t=unique(eq+list(add),h)
                    if t is None or any(not 0<=v<=1 for v in t): continue
                    u=tuple(a+b for a,b in zip(loc,t))
                    if tuple(sorted(u))!=u: continue
                    c=Counter(u)
                    found=tuple(v for v in u if 0<v<n and c[v]%2==1)
                    # Remove all but one instance of any remaining odd multiplicity.
                    found=tuple(sorted(set(found)))
                    break
                if found is not None: return found
    raise AssertionError(("no split",density))

def paths(edges, a, b):
    x=a^b
    color={e: (1 if e in a else -1) for e in x}
    inc={}
    for e in sorted(x):
        for v in edges[e]:
            inc.setdefault(v, ([], []))[color[e]<0].append(e)
    neigh={e:[] for e in x}
    for lst in inc.values():
        for e,f in zip(*lst):
            neigh[e].append(f); neigh[f].append(e)
    left=set(x)
    for start in [e for e in sorted(x) if len(neigh[e])<2]+sorted(x):
        if start not in left: continue
        circ=len(neigh[start])==2
        trail=[]
        e=start
        while True:
            left.remove(e); trail.append((e,color[e]))
            z=next((f for f in neigh[e] if f in left),None)
            if z is None: break
            e=z
        assert all(u[1]==-v[1] for u,v in zip(trail,trail[1:]))
        if circ: assert trail[-1][1]==-trail[0][1]
        yield trail,circ

def pieces(trail,circ,L):
    if len(trail)<=L: return [(trail,circ)],0
    t=int(circ)
    pp=[]
    for i in range(t,len(trail),L+1):
        pp.append((trail[i:i+L],False))
        t+=i+L<len(trail)
    assert sum(len(p) for p,_ in pp)+t==len(trail)
    return pp,t

def repaired_group(group,budget):
    row=[]; ranges=[]
    for owner,trail,circ in group:
        i=len(row)
        row.extend((owner,e,c) for e,c in trail)
        ranges.append((i,len(row),circ))
    n=len(row)
    d=len(budget)+1
    den=[tuple(c*ax[e] for ax in budget)+(c,) for _,e,c in row]
    cuts=split_hr(den)
    coeff=[]
    abc=(0,)+cuts+(n,)
    for i in range(n):
        z=sum((-1)**j*max(F(0),min(i+1,b)-max(i,a)) for j,(a,b) in enumerate(zip(abc,abc[1:])))
        coeff.append(z)
    assert all(sum(v*w[k] for v,w in zip(coeff,den))==0 for k in range(d))
    deleted={int(t) for t in cuts if t!=int(t)}
    for i,j,c in ranges:
        deleted.update(int(t)-1 for t in cuts if t==int(t) and i<t<j)
        if c and i not in deleted and j-1 not in deleted and coeff[i]!=coeff[j-1]:
            deleted.add(i)
    assert len(deleted)<=2*d
    assert all(abs(coeff[i])==1 for i in range(n) if i not in deleted)
    ans=[[(u,e) for i,(u,e,c) in enumerate(row) if i not in deleted and c*coeff[i]==sign] for sign in [-1,1]]
    for sign in [-1,1]:
        ids={i for i,(_,_,c) in enumerate(row) if i not in deleted and c*coeff[i]==sign}
        for i,j,c in ranges:
            assert all(not(k in ids and k+1 in ids) for k in range(i,j-1))
            assert not(c and i in ids and j-1 in ids)
        for ax in list(budget)+[[1]*(max(e for _,e,_ in row)+1)]:
            assert 2*sum(ax[e] for _,e in ans[(sign+1)//2])<=sum(ax[e] for _,e,_ in row)
    return ans,len(deleted),len(row)

def feasible(edges,S,caps):
    c=Counter(v for e in S for v in edges[e])
    return all(c[v]<=caps[v] for v in c)

def stage(edges,aa,caps,budget,L,rng,all_signs,stats):
    s=len(aa)//2
    out=[aa[2*i]&aa[2*i+1] for i in range(s)]
    raw=[]; K=D0=0
    m=len(budget); d=m+1
    for j in range(s):
        for trail,circ in paths(edges,*aa[2*j:2*j+2]):
            K+=len(trail)
            pp,c=pieces(trail,circ,L); D0+=c
            stats['long_split_trails']+=bool(c)
            raw.extend((j,t,cc) for t,cc in pp)
    assert D0*L<=2*K
    G=[]; cur=[]; k=0
    for op in raw:
        cur.append(op); k+=len(op[1])
        if k>=L:
            G.append(cur); cur=[]; k=0
    if cur: G.append(cur)
    assert (len(G)-1)*L<=K
    gs=[repaired_group(g,budget) for g in G]
    stats['groups']+=len(gs)
    D1=sum(D for _,D,_ in gs)
    assert D1<=2*d*len(gs)
    assert sum(n*n for _,_,n in gs)<=2*L*K
    assert 2*sum(map(len,out))+K==sum(map(len,aa))
    for _ in range(5):
        ac=rng.randint(-1,1)
        q=[ac if rng.randrange(2) else rng.randint(-1,1) for e in edges]
        assert sum((sum(q[e] for _,e in a[0])-sum(q[e] for _,e in a[1]))**2 for a,_,_ in gs)<=2*L*K
    signs=list(product([0,1],repeat=len(gs))) if all_signs and len(gs)<=8 else [tuple(rng.randrange(2) for _ in gs)]
    input_c=Counter(e for a in aa for e in a)
    output_c=Counter()
    for sigma in signs:
        z=[S.copy() for S in out]
        for (mirror,_,_),q in zip(gs,sigma):
            for j,e in mirror[q]: z[j].add(e)
        assert all(feasible(edges,S,caps) for S in z)
        for ax in list(budget)+[[1]*len(edges)]:
            assert 2*sum(ax[e] for S in z for e in S)<=sum(ax[e] for S in aa for e in S)
        assert sum(input_c.values())-2*sum(map(len,z))<=D0+2*D1
        output_c.update(e for S in z for e in S)
        stats['mirror_assignments']+=1
    if len(signs)==2**len(gs):
        assert all(2*output_c[e]<=len(signs)*input_c[e] for e in output_c)
        assert sum(len(signs)*input_c[e]-2*output_c[e] for e in input_c)==len(signs)*(D0+D1)
        stats['exact_marginal_stages']+=1
    stats['stages']+=1
    return z

def greedy(edges,caps,rng):
    p=list(range(len(edges))); rng.shuffle(p)
    q=caps.copy(); S=set()
    for e in p:
        u,v=edges[e]
        if q[u] and q[v] and rng.randrange(3):
            S.add(e); q[u]-=1; q[v]-=1
    return S

def small_and_large():
    r=Random(428); stats=Counter()
    for trial in range(180):
        n=r.randrange(3,9)
        edges=[tuple(r.sample(range(n),2)) for _ in range(r.randrange(n,3*n))]
        caps={i:r.randrange(1,4) for i in range(n)}
        aa=[greedy(edges,caps,r) for i in range(2**r.randrange(1,4))]
        budget=[[r.randrange(5) for e in edges] for _ in range(trial%3)]
        while len(aa)>1:
            aa=stage(edges,aa,caps,budget,r.randrange(2,9),r,True,stats)
    # Actual theorem-scale large runs, hard quota instances with one colour row.
    for j,n in enumerate([180,224,300,410,560,704]):
        E=[(i,(i+1)%(2*n)) for i in range(2*n)]
        caps={v:1 for v in range(2*n)}
        a=set(range(0,2*n,2)); b=set(range(1,2*n,2))
        dd=2; rbd=n//(1+j%2)
        aa=[a,b,b,a]
        target=n
        total_q=n//2
        while len(aa)>1:
            s=len(aa)//2
            # exact ceil(32(d+1)R sqrt(s)/rbd)
            U=(32*(dd+1)*n)**2*s
            L=isqrt(U)//rbd
            if (L*rbd)**2<U: L+=1
            aa=stage(E,aa,caps,[[i%2 for i in range(2*n)]],L,r,False,stats)
        assert len(aa[0])>=target-rbd
        assert sum(e%2 for e in aa[0])<=total_q
    return stats

def lower():
    masks=0; witnesses=0
    for n in range(4,10):
        m=2*n; full=(1<<m)-1
        for x in range(1<<m):
            if x & ((x<<1)&full | (x>>(m-1))): continue
            yy=[(x>>(2*i))&1 for i in range(n)]
            bb=[(x>>(2*i+1))&1 for i in range(n)]
            df=n-x.bit_count()
            assert sum(a>b for a,b in zip(yy,yy[1:]+yy[:1]))<=df
            assert sum(a>b for a,b in zip(bb,bb[1:]+bb[:1]))<=df
            masks+=1
        if n%2==0:
            a=set(range(0,n,2))
            b={2*i+1 for i in range(n) if 2*i not in a and 2*((i+1)%n) not in a}
            assert len(a)==n//2 and len(b)==n//2-1
    rr=Random(4281)
    for trial in range(400):
        n=rr.randrange(16,220 if trial<80 else 2000)
        z=rr.randrange(0,min(n,25))
        change=set(rr.sample(range(n),min(2*z,n)))
        zz=[0]
        for i in range(1,n): zz.append(zz[-1]^(i in change))
        D=sum(a>b for a,b in zip(zz,zz[1:]+zz[:1]))
        r=F(D,2)+rr.randrange(5)
        H=max(1,int(n/(16*(r+1))))
        scaled=[sum(2*a-1 for a in zz[i:i+H]) for i in range(0,n,H)]
        Q=sum(a*a for a in scaled)
        assert 64*Q*(r+1)>=n*n
        if trial<80:
            dist={0:1}
            for b in scaled:
                nxt=Counter()
                for y,w in dist.items():
                    nxt[y+b]+=w; nxt[y-b]+=w
                dist=nxt
            count=2**len(scaled)
            assert sum(dist.values())==count
            assert sum(w*x*x for x,w in dist.items())==count*Q
            assert sum(w*x**4 for x,w in dist.items())<=3*count*Q*Q
            assert 12*sum(w for x,w in dist.items() if 2*x*x>=Q)>=count
            witnesses+=1
    return masks,witnesses

if __name__=='__main__':
    print(dict(sorted(small_and_large().items())))
    print("cycle independent-set masks, exact sign moment witnesses:",lower())
