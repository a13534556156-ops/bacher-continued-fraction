"""Independent matrix-compression replay for TV #317A (prime finite fields)."""
from itertools import product
from random import Random


def row_reduce(rows, n, p):
    a = [list(row) for row in rows]
    pivots = []
    for j in range(n):
        m = len(pivots)
        r = next((k for k in range(m, len(a)) if a[k][j]%p), None)
        if r is None:
            continue
        a[r], a[m] = a[m], a[r]
        inv = pow(a[m][j]%p,-1,p)
        a[m] = [v*inv%p for v in a[m]]
        for k,row in enumerate(a):
            if k != m and row[j]:
                a[k] = [(x-row[j]*y)%p for x,y in zip(row,a[m])]
        pivots.append(j)
    return a[:len(pivots)], pivots


def kernel(rows, n, p):
    red,piv = row_reduce(rows,n,p)
    out = []
    for col in range(n):
        if col not in piv:
            v = [0]*n
            v[col] = 1
            for row,j in zip(red,piv):
                v[j] = -row[col]%p
            out.append(tuple(v))
    return out


def dot(a,b,p):
    return sum(x*y for x,y in zip(a,b))%p


def to_rows(cols):
    return tuple(zip(*cols))


def compress(a,b,p):
    n = len(a)
    diffs = tuple(tuple((y-x)%p for x,y in zip(u,v)) for u,v in zip(a,b))
    annihilators = kernel(diffs,n,p)
    d = n-len(annihilators)
    coords = list(annihilators)
    complement = []
    for i in range(n):
        e = tuple(int(j==i) for j in range(n))
        if len(row_reduce(coords+[e],n,p)[1]) > len(coords):
            coords.append(e)
            complement.append(i)
    assert len(complement) == d
    upper = tuple(tuple(dot(f,u,p) for u in a) for f in annihilators)
    if len(row_reduce(upper,n,p)[1]) < n-d:
        return None
    kn = kernel(upper,n,p)
    assert len(kn) == d
    low = to_rows(a)
    base = tuple(dot(low[i],v,p) for i in complement for v in kn)
    increments = tuple(
        tuple(dif[i]*v[k]%p for i in complement for v in kn)
        for k,dif in enumerate(diffs)
    )
    return d,base,increments


def check_small(x, d, p):
    return not d or len(row_reduce([x[j:j+d] for j in range(0,len(x),d)],d,p)[1]) == d


def additive(x,y,p,sgn=1):
    return tuple((a+sgn*b)%p for a,b in zip(x,y))


def dp_witness(data,p):
    if data is None:
        return None,0
    d,base,inc = data
    zero = (0,)*(d*d)
    reach = {zero:None}
    states = [zero]
    total = zero
    for i,v in enumerate(inc):
        total = additive(total,v,p)
        old = len(states)
        for k in range(old):
            s = states[k]
            t = additive(s,v,p)
            if t not in reach:
                reach[t] = (s,i)
                states.append(t)
    numer = len(states)
    assert numer <= p**len(row_reduce(inc,d*d,p)[1])
    end = additive(base,total,p)
    for t in states:
        if check_small(additive(base,t,p),d,p) and check_small(additive(end,t,p,-1),d,p):
            out = [0]*len(inc)
            while reach[t] is not None:
                t,i = reach[t]
                assert not out[i]
                out[i] = 1
            return tuple(out),numer
    return None,numer


def eval_comp(data, mask, p):
    if data is None:
        return False
    d,base,inc = data
    s = base
    for v,k in zip(inc,mask):
        if k:
            s = additive(s,v,p)
    return check_small(s,d,p)


def det_inv(cols, p):
    # Complementary direct check, working with column dependence instead of the
    # quotient coordinate transform.
    piv = {}
    for v in cols:
        w = list(v)
        for j in range(len(w)):
            if w[j] and j in piv:
                w = [(x-w[j]*y)%p for x,y in zip(w,piv[j])]
            elif w[j]:
                fac = pow(w[j],-1,p)
                piv[j] = [x*fac%p for x in w]
                break
        else:
            return False
    return True


def direct(a,b,mask,p):
    return det_inv([v if k else u for u,v,k in zip(a,b,mask)],p)


def main():
    rng=Random(317)
    for p in (2,3,5):
        masks_checked = 0
        decided = 0
        for n in range(1,8):
            nn = tuple(product(range(2),repeat=n))
            for dd in range(min(n,3)+1):
                for j in range(12):
                    a = [tuple(rng.randrange(p) for i in range(n)) for k in range(n)]
                    D = [tuple(rng.randrange(p) for i in range(n)) for k in range(dd)]
                    b = []
                    for v in a:
                        for z in D:
                            v = additive(v,z,p,rng.randrange(p))
                        b.append(v)
                    data=compress(a,b,p)
                    hist = {}
                    for m in nn:
                        actual = direct(a,b,m,p)
                        assert eval_comp(data,m,p) == actual
                        hist[m] = actual
                    exists = any(hist[m] and hist[tuple(1-k for k in m)] for m in nn)
                    w,state_count=dp_witness(data,p)
                    assert (w is not None) == exists
                    if w is not None:
                        assert hist[w] and hist[tuple(1-k for k in w)]
                    masks_checked += len(nn)
                    decided += 1
        print(f"GF({p}): {decided:,} random paired systems; {masks_checked:,} Boolean masks compared to direct ranks.")
    for p,n,d in ((2,60,3),(3,40,2),(5,25,2)):
        a = [tuple(int(i==k) for i in range(n)) for k in range(n)]
        for _ in range(20*n):
            i,j=rng.sample(range(n),2)
            a[i]=additive(a[i],a[j],p,rng.randrange(1,p))
        b = [
            tuple((v[i]+(rng.randrange(p) if i<d else 0))%p for i in range(n))
            for v in a
        ]
        data=compress(a,b,p)
        assert data is not None and data[0] <= d
        w,st=dp_witness(data,p)
        if w is not None:
            assert direct(a,b,w,p) and direct(a,b,tuple(1-k for k in w),p)
        print(f"Large GF({p}), n={n}, rank_bound={d}: {st} states; witness={w is not None}.")


if __name__ == '__main__':
    main()
