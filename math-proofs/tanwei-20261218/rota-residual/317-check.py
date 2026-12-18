"""Stdlib replay for TV #317; tests not substituted for the general proof."""
from itertools import product


def independent2(cols):
    sums = {0}
    for v in cols:
        if v in sums:
            return False
        sums |= {s ^ v for s in sums}
    return True


def rank2(cols):
    sums = {0}
    for v in cols:
        sums |= {s ^ v for s in sums}
    return len(sums).bit_length() - 1


def low_weight_bound_f2():
    n = 3
    vectors = range(1 << n)
    masks = tuple(tuple((m >> i) & 1 for i in range(n)) for m in vectors)
    rank3 = {row: independent2(row) for row in product(vectors, repeat=n)}
    parity_obstacles = 0
    cases = 0
    for flat in product(vectors, repeat=2*n):
        pairs = tuple(zip(flat[:n], flat[n:]))
        d = rank2(a ^ b for a, b in pairs)
        states = tuple(rank3[tuple(p[bit] for p, bit in zip(pairs, mask))] for mask in masks)
        full = tuple(m for m in vectors if states[m] and states[m ^ 7])
        low = tuple(m for m in full if m.bit_count() <= max(0, 2*d-1))
        assert bool(full) == bool(low)
        if d <= 1:
            accepted = tuple(m for m in vectors if states[m])
            if not full:
                forced = (not accepted) or any(
                    len({m & (1 << i) for m in accepted}) == 1 for i in range(n)
                )
                if not forced:
                    assert set(accepted) == {m for m in vectors if m.bit_count()%2} or (
                        set(accepted) == {m for m in vectors if m.bit_count()%2 == 0}
                    )
                    assert all(sum(bool(m & (1 << i)) for m in accepted) == 2 for i in range(n))
                    parity_obstacles += 1
        cases += 1
    print(f"GF(2), n=3: {cases:,} ordered pair systems; {parity_obstacles:,} balanced rank-1 parity failures.")


def low_weight_bound_f3():
    n = 2
    V = tuple(product(range(3), repeat=n))
    masks = tuple(product(range(2), repeat=n))
    det = lambda a, b: (a[0]*b[1] - a[1]*b[0])%3
    cases = 0
    for a, b, c, d in product(V, repeat=4):
        pairs = ((a,b), (c,d))
        diffs = tuple(tuple((x-y)%3 for x,y in zip(v,w)) for v,w in pairs)
        diff_rank = 2 if det(*diffs) else int(any(v != (0,0) for v in diffs))
        state = {m: det(*(p[k] for p,k in zip(pairs,m))) for m in masks}
        full = tuple(m for m in masks if state[m] and state[tuple(1-t for t in m)])
        assert bool(full) == any(sum(m) <= 2*diff_rank for m in full)
        if diff_rank <= 1 and not full:
            accepted = tuple(m for m in masks if state[m])
            assert not accepted or any(len({m[i] for m in accepted}) == 1 for i in range(n))
        cases += 1
    print(f"GF(3), n=2: {cases:,} ordered pair systems.")


def latin_family(n):
    t = n//3
    H = (0,t,2*t)
    labels = {i:j for j,i in enumerate(H)}
    labels.update({i:j+3 for j,i in enumerate(i for i in range(n) if i not in H)})
    m = [[1 << labels[(i+j)%n] for j in range(n)] for i in range(n)]
    trap = ((1,2,4), (2,1,7), (4,3,5))
    for i, row in zip(H, trap):
        for j,v in zip(H,row):
            m[i][j] = v
    # Gaussian style rank for large tests, independently of small-field subset spans.
    def basis(cols):
        saved = {}
        for v in cols:
            while v and v.bit_length() in saved:
                v ^= saved[v.bit_length()]
            if not v:
                return False
            saved[v.bit_length()] = v
        return len(saved) == n
    def col(bits):
        return tuple(m[i][H[1+bits[i]]] for i in range(n))
    assert all(basis(row) for row in m)
    assert all(basis(tuple(m[i][j] for i in range(n))) for j in range(n) if j not in H[1:])
    ok = []
    for v in product(range(2), repeat=3):
        choices = [0]*n
        for i,b in zip(H,v):
            choices[i] = b
        good = basis(col(choices))
        other_good = basis(col([1-b for b in choices]))
        assert good != other_good
        if good:
            ok.append(v)
    assert ok == [(0,0,1),(0,1,0),(1,0,0),(1,1,1)]
    double = []
    for k,v in enumerate(ok):
        choices = [k%2]*n
        for i,b in zip(H,v):
            choices[i] = b
        assert basis(col(choices))
        double.append(choices)
    assert all(sum(row[i] for row in double) == 2 for i in range(n))
    repaired = ((1,2,4), (2,7,1), (5,4,3))
    for i,row in zip(H,repaired):
        assert sorted(row) == sorted(m[i][j] for j in H)
        for j,v in zip(H,row):
            m[i][j] = v
    assert all(basis(tuple(m[i][j] for i in range(n))) for j in range(n))


if __name__ == "__main__":
    low_weight_bound_f2()
    low_weight_bound_f3()
    nn = (3,6,9,12,21,30,60)
    for n in nn:
        latin_family(n)
    print("Latin lifts checked at n =", nn)
