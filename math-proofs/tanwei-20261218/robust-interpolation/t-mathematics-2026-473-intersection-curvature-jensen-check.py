#!/usr/bin/env python3
"""#473: rational coordinate-Jensen LP and exact controls; standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
from random import Random


def grid(points):
    axes = [sorted(set(map(F, a))) for a in zip(*points)]
    pts = list(product(*axes))
    pos = {p: i for i, p in enumerate(pts)}
    spl = []
    ranges = [range(len(a)) for a in axes]
    for inds in product(*ranges):
        p = tuple(a[j] for a, j in zip(axes, inds))
        for k, j in enumerate(inds):
            a = axes[k]
            if 0 < j < len(a)-1:
                lo, hi = a[j-1], a[j+1]
                q = p[:k]+(lo,)+p[k+1:]
                r = p[:k]+(hi,)+p[k+1:]
                al = (hi-p[k])/(hi-lo)
                spl.append((pos[p], pos[q], pos[r], al))
    return pts, pos, spl


def phase1(pts, pos, spl, x, mu):
    """Return 'split' with nonnegative occupations, or 'separate' with a nodal witness."""
    n, m = len(pts), len(spl)
    assert sum(mu.values()) == 1 and all(v >= 0 for v in mu.values())
    b = [(F(1) if p == x else F(0))-mu.get(p, F(0)) for p in pts]
    sig = [-1 if v < 0 else 1 for v in b]
    T = [[F(0)]*(m+n)+[abs(v)] for v in b]
    for i, row in enumerate(T):
        row[m+i] = F(1)
    for k, (i,j,l,a) in enumerate(spl):
        T[i][k], T[j][k], T[l][k] = F(sig[i]), -sig[j]*a, -sig[l]*(1-a)
    bas = list(range(m,m+n))
    while True:
        artificial_rows = [i for i,h in enumerate(bas) if h >= m]
        # max objective -sum of artificial variables; Bland entering and leaving.
        enter = next((j for j in range(m+n)
                      if sum(T[i][j] for i in artificial_rows) > (j >= m)), None)
        if enter is None:
            if any(T[i][-1] for i in artificial_rows):
                g = [-sig[j]*sum((T[i][m+j] for i in artificial_rows), F(0))
                     for j in range(n)]
                assert sum(g[i]*b[i] for i in range(n)) < 0
                assert all(g[i] >= a*g[j]+(1-a)*g[l] for i,j,l,a in spl)
                return 'separate', g
            w = [F(0)]*m
            for i,j in enumerate(bas):
                if j < m:
                    w[j] = T[i][-1]
            assert all(v >= 0 for v in w)
            assert split_balance(n,spl,w) == b
            return 'split', w
        _, _, leave = min((row[-1]/row[enter], bas[i], i)
                          for i,row in enumerate(T) if row[enter] > 0)
        row = [x / T[leave][enter] for x in T[leave]]
        T[leave] = row
        for i in range(n):
            z = T[i][enter]
            if i != leave and z:
                T[i] = [a-z*y for a,y in zip(T[i],row)]
        bas[leave] = enter


def split_balance(n, spl, w):
    b = [F(0)]*n
    for (i,j,l,a), z in zip(spl,w):
        b[i] += z
        b[j] -= z*a
        b[l] -= z*(1-a)
    return b


def solve(A,b):
    M = [[F(v) for v in r]+[F(v)] for r,v in zip(A,b)]
    n = len(M)
    for j in range(n):
        i = next(i for i in range(j,n) if M[i][j])
        M[j], M[i] = M[i], M[j]
        r = [x/M[j][j] for x in M[j]]
        M[j] = r
        for i in range(n):
            z = M[i][j]
            if i != j and z:
                M[i] = [a-z*b for a,b in zip(M[i],r)]
    return [r[-1] for r in M]


def transition_law(pts, spl, start, probs):
    """Given unconditional split probabilities at each state, solve for stopped law."""
    n = len(pts)
    Q = [[F(0)]*n for _ in range(n)]
    pstop = [F(1)]*n
    for (i,j,l,a), v in zip(spl,probs):
        pstop[i] -= v
        Q[i][j] += v*a
        Q[i][l] += v*(1-a)
    assert all(v >= 0 for v in pstop)
    occup = solve([[int(i==j)-Q[j][i] for j in range(n)] for i in range(n)],
                  [int(i==start) for i in range(n)])
    mu = {p: pstop[i]*occup[i] for i,p in enumerate(pts) if pstop[i]*occup[i]}
    assert all(v >= 0 for v in occup) and sum(mu.values()) == 1
    return mu, occup


def check_throughput(pts, pos, spl, x, mu, w):
    thru = [mu.get(p,F(0)) for p in pts]
    for (i,_,_,_), z in zip(spl,w):
        thru[i] += z
    probs = [z/thru[i] if z else F(0) for (i,j,l,a), z in zip(spl,w)]
    end, occup = transition_law(pts,spl,pos[x],probs)
    assert end == mu and occup == thru
    cost = sum(v*sum((p[k]-x[k])**2 for k in range(len(x)))
               for p,v in mu.items())
    assert sum(z*sum((pts[i][k]-pts[j][k])*(pts[l][k]-pts[i][k])
                     for k in range(len(x)))
               for (i,j,l,a),z in zip(spl,w)) == cost


def run_lp(x,mu,expected):
    pts,pos,spl = grid([x,*mu])
    answer,c = phase1(pts,pos,spl,x,mu)
    assert answer == expected
    if answer == 'split':
        check_throughput(pts,pos,spl,x,mu,c)
    return len(pts), len(spl)


def stats(mu):
    d = len(next(iter(mu)))
    x = tuple(sum(p[k]*w for p,w in mu.items()) for k in range(d))
    S = [[sum(w*(p[i]-x[i])*(p[j]-x[j]) for p,w in mu.items())
          for j in range(d)] for i in range(d)]
    return x,S


def det(A):
    if not A:
        return F(1)
    return sum((-1)**j * a * det([row[:j]+row[j+1:] for row in A[1:]])
               for j,a in enumerate(A[0]))


def psd(A):
    n = len(A)
    return all(det([[A[i][j] for j in inds] for i in inds]) >= 0
               for r in range(1,n+1) for inds in combinations(range(n),r))


def admissible(Q, Hs):
    for H in Hs:
        for sign in (-1,1):
            assert psd([[h+sign*q for h,q in zip(r,s)] for r,s in zip(H,Q)])


def main():
    H2 = [[[1,0],[0,2]],[[2,0],[0,1]]]
    eps = F(2,1215)
    mu3 = {(-2,1):F(4,9), (1,-2):F(4,9), (4,4):F(1,9)}
    x,S = stats(mu3)
    assert x == (0,0) and S == [[4,0],[0,4]]
    m3 = run_lp(x,mu3,'separate')
    g = lambda p: -max(0,1-p[0])**3*max(0,1-p[1])**3
    assert sum(w*g(p) for p,w in mu3.items())-g(x) == 1
    assert eps*486 == F(4,5) and eps*(486+729) == 2
    recovered = 4+eps
    assert recovered == F(4862,1215)
    n2 = 0
    for u,v in product((F(j,4) for j in range(-8,17)), repeat=2):
        a,b = max(0,1-u),max(0,1-v)
        A,B,D = 6*a*b**3,6*a**3*b,9*a*a*b*b
        admissible([[1-eps*A,-eps*D],[-eps*D,1-eps*B]],H2)
        n2 += 1

    H3 = [[[int(i==j)*(1 if i==k else 2) for j in range(3)]
           for i in range(3)] for k in range(3)]
    U = [F(-1,2),F(1,2)]
    full = list(product(U,repeat=3))
    mu8 = {p:F(1,8) for p in full}
    mu4 = {p:F(1,4) for p in full if p[0]*p[1]*p[2] > 0}
    assert stats(mu8)==stats(mu4)==((0,0,0),[[F(1,4)*int(i==j) for j in range(3)]
                                           for i in range(3)])
    m8 = run_lp((0,0,0),mu8,'split')
    m4 = run_lp((0,0,0),mu4,'separate')
    s3 = 0
    for u in product([F(i,4) for i in range(-2,3)],repeat=3):
        Q = [[F(23,24) if i==j else u[3-i-j]/4 for j in range(3)] for i in range(3)]
        admissible(Q,H3)
        s3 += 1
    assert F(23,24)*F(3,8)+F(1,32)==F(3,8)+F(1,64)

    # A genuine cyclic stopped splitting; no site pair shares a coordinate.
    cycle = [(0,0),(1,0),(1,1),(0,1)]
    ends = [(-1,0),(1,-1),(2,1),(0,2)]
    pts,pos,spl = grid([*cycle,*ends])
    w = [F(0)]*len(spl)
    mu = {p:F(8>>k,15) for k,p in enumerate(ends)}
    for k in range(4):
        i,j,l = map(pos.get,(cycle[k],cycle[(k+1)%4],ends[k]))
        ind = next(t for t, (a,b,c,z) in enumerate(spl)
                   if a==i and {b,c}=={j,l} and z==F(1,2))
        w[ind] = F(16>>k,15)
    assert all(a[0] != b[0] and a[1] != b[1] for a,b in combinations(ends,2))
    check_throughput(pts,pos,spl,(0,0),mu,w)
    mcycle = run_lp((0,0),mu,'split')
    assert sum(w)==2

    # Distinct, diagonally covariant noncollinear triples, both classifications.
    counts = [0,0]
    used = set()
    for tri in combinations(list(product(range(-2,3),repeat=2)),3):
        a,b,c = tri
        if (b[0]-a[0])*(c[1]-a[1]) == (b[1]-a[1])*(c[0]-a[0]):
            continue
        aligned = any(u[0]==v[0] or u[1]==v[1] for u,v in combinations(tri,2))
        if counts[aligned] >= 32:
            if min(counts)>=32:
                break
            continue
        for a0 in range(1,7):
            for a1 in range(1,8-a0):
                mu3g = dict(zip(tri,map(lambda z:F(z,8), [a0,a1,8-a0-a1])))
                x,S = stats(mu3g)
                if S[0][1] or tri in used:
                    continue
                if not aligned:
                    assert all(v[0]!=x[0] and v[1]!=x[1] for v in tri)
                    dirs = {tuple(1 if v[k]>x[k] else -1 for k in range(2)) for v in tri}
                    assert len(dirs)<4
                run_lp(x,mu3g, 'split' if aligned else 'separate')
                used.add(tri)
                counts[aligned] += 1
    assert counts == [32,32], counts

    # Random stopped grid transitions: independent linear solve generates the
    # target; Phase I recovers a (possibly different) exact certificate.
    rng = Random(473)
    random_count = 0
    for d,r in [(2,4),(3,3)]:
        lattice = [(0,)*d,(r-1,)*d]+[(j,)*d for j in range(1,r-1)]
        pts,pos,spl = grid(lattice)
        x = (1,)*d
        for _ in range(10):
            probs = [F(rng.randrange(1,8), 8*(len(x)+1)) for _ in spl]
            mur,_ = transition_law(pts,spl,pos[x],probs)
            assert stats(mur)[0]==x
            ans,w = phase1(pts,pos,spl,x,mur)
            assert ans == 'split'
            check_throughput(pts,pos,spl,x,mur,w)
            random_count += 1
    print('exact nodal alternatives:', sum(counts)+random_count+4,
          '(32/32 generic/aligned triangles, 20 generated laws, 4 named inputs)')
    print('three-site, cube product, cube parity, T4 grid (nodes, splits):',m3,m8,m4,mcycle)
    print('T4 stop masses:',*[str(mu[p]) for p in ends],'; mean split count:',sum(w for w in [F(16,15),F(8,15),F(4,15),F(2,15)]))
    print('2D/3D exact pointwise Hessian checks:', n2,s3)
    print('strict witnesses:', recovered,'vs 4;',F(25,64),'vs',F(3,8))
    print('author replay: PASS')


if __name__ == '__main__':
    main()
