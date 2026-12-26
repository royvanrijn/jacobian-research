"""Integer checks for ERDOS_404_POSITIVE_FILTER_CUT.md. Python 3."""
from fractions import Fraction
from itertools import product
from math import prod


def centered(z, Q):
    return (z + Q//2) % Q - Q//2


def weights(N, length, Q):
    out = [1]
    for j in range(1, length):
        out.append(out[-1] * (N-length+j) % Q)
    return out


def matching(rows, Q):
    """Match one representative per full group. Widths here are in Q-ths."""
    m, n = len(rows), len(rows[0])
    graph = {}
    for i, row in enumerate(rows):
        assert len(row) == n and sum(map(abs, row)) >= Q*m
        order = sorted(range(n), key=lambda j: -abs(row[j]))
        for g in range(n//m):
            graph[i, g] = order[g*m:(g+1)*m]
    used = {}

    def augment(key, visited):
        for j in graph[key]:
            if j in visited:
                continue
            visited.add(j)
            if j not in used or augment(used[j], visited):
                used[j] = key
                return True
        return False

    for key in graph:
        assert augment(key, set())
    assert len(used) == len(graph)
    for i, row in enumerate(rows):
        selected = [j for j, (r, _) in used.items() if r == i]
        assert len(selected) == n//m
        width = sum(abs(row[j]) for j in selected)
        assert m*width >= sum(map(abs, row))-m*(Q//2)
        assert 2*width >= Q
        # Starting with all negative phases, verify the three actual masks
        # bracketing the first half turn by modular gaps, without cosines.
        mask = {j for j in selected if row[j] < 0}
        def phase():
            return sum(row[j] for j in mask) % Q
        start = prev = phase()
        for j in selected:
            mask.symmetric_difference_update([j])
            now = phase()
            assert (now-prev) % Q == abs(row[j])
            if 2*((now-start) % Q) >= Q:
                a, b = (prev-start) % Q, (now-start) % Q
                assert 0 <= a <= b and 2*max(a, b-a, Q-b) <= Q
                break
            prev = now
        else:
            raise AssertionError("half turn not reached")
    return len(used)


def actual_pool():
    p, layers, r = 257, 64, 5
    Q = p**(layers-1+r)
    for N in [p**r, 3*p**(r+1), Q]:
        ws = weights(N, layers*p, Q)
        pool = [ws[j*p+i] for j in range(layers) for i in (0, 1)]
        ks = [1, 2, 5, p, p+7, p**2, 2*p**3]
        rows = [[centered(k*w, Q) for w in pool] for k in ks]
        count = matching(rows, Q)
        print("257 pool, N / p^r", N//p**r if N != Q else "p^63",
              "assigned", count, "sites, integer width floors",
              [sum(map(abs, row))//Q for row in rows])
    # Adversarially coincident rankings, including a partial final group.
    assert matching([[50]*6 + [5, 0]]*3, 101) == 6


def cyclotomic_zero(poly, p):
    # For Q a p-power, Phi_Q has ones at the multiples of Q/p.
    d = len(poly)//p
    return poly[d:] == poly[:-d]


def grouped_match():
    p, q, Q = 3, 27, 243
    # In each of three layers pick none, offset 1 or offset 2.
    # This leaves offset 0 in each of the first two layers for shifts.
    for N in (27, 81, Q):
        ws = weights(N, 3*p, Q)
        sums = [sum(ws[j*p+i] for j, i in enumerate(I) if i) % Q
                for I in product(range(3), repeat=3)]
        assert sorted(z % q for z in sums) == list(range(q))
        shifted = {(z+u*ws[0]+v*ws[p]) % Q
                   for z in sums for u, v in product(range(2), repeat=2)}
        y = next(z for z in range(Q) if z not in shifted)
        for layer in range(3):
            lower = p**layer
            mod = Q//lower
            fine = [v for v in range(mod) if v % (Q//q)]
            assert sum((z-y) % lower == 0 for z in sums) * lower == q
            for v in fine:
                hist = [0]*Q
                for z in sums:
                    for k in range(v, Q, mod):
                        hist[k*(z-y) % Q] += 1
                    if (z-y) % lower == 0:
                        hist[v*(z-y) % Q] -= lower
                assert cyclotomic_zero(hist, p)
            for I in product(range(2), repeat=2-layer):
                x = sum(ws[(j+layer)*p]*i for j, i in enumerate(I))
                assert x % lower == 0
                hist = [0]*Q
                hist[0] = q
                for v in fine:
                    for z in sums:
                        if (z-y) % lower == 0:
                            hist[v*(z-y+x) % Q] += lower
                assert cyclotomic_zero(hist, p)
        print("3 exact matched cuts, N", N, "missed", y,
              "attained with all shifts", len(shifted))


def pair_prediction():
    p, u, beta = 257, 2, 7
    Q = p**(u+1)
    pairs = [set(), set()]
    for v in range(p):
        Y = p + p**u*v
        B = prod(range(Y-p+1, Y+1))
        assert B % p == 0 and B % p**2
        alpha = beta * pow(B//p, -1, p**u) % p**u
        F = [prod(range(Y-p+1, Y-p+j+1)) % Q for j in range(4)]
        for t in range(p):
            k = alpha + p**u*t
            assert k*B % Q == p*beta
            for j, offset in enumerate((0, 2)):
                x, z = (k*F[i] % Q for i in (offset, offset+1))
                assert (z*pow(x, -1, Q)+p-offset-1) % Q == Y
                pairs[j].add((x, z))
    assert all(len(s) == p**2 for s in pairs)
    for g in (1, 2, 3, p-1, p, p+1, p**2):
        L = p
        while L < p*g:
            L *= p
        assert L <= p*p*g
        if g > 1:
            assert L-p >= 18*g and 2**18 > p**2
        for offset in (0, 2):
            assert prod(range(L-offset, L)) % p != 0
        assert max(L**(2*p+1), (L+1)**2*(p*g)**4) <= (p*p*g)**(2*p+4)
    print("distinct pairs in one actual jump", [len(s) for s in pairs])


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    k = Fraction(365, 1000)
    assert 3*k/2 == Fraction(5475, 10000) > Fraction(1, 2)
    assert 5*k/2 < k + Fraction(63, 100) == Fraction(995, 1000) < 1
    actual_pool()
    grouped_match()
    pair_prediction()


if __name__ == "__main__":
    main()
