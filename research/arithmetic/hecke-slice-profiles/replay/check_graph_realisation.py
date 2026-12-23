"""Exact controls for HECKE_GRAPH_REALISATION.md. Requires PARI/GP on PATH."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, prod

from check_selmer_line import gp, realize


def starting_twist():
    graph = realize(["0000"]*4, 683)
    vertices = graph["primes"]
    assert vertices == [73, 239, 641, 683]
    delta = prod(vertices)
    assert delta % 4 == 1 and delta == 7638348941
    out = gp(f"""
E=ellinit([1,-1,1,-9,-8]); A=elltwist(E,{delta});
print(polisirreducible(elldivpol(A,2))); print(ellglobalred(A)[1]); print(ellrank(A));
""")
    assert out.splitlines() == ["1", str(431*delta**2), "[0, 0, 4, []]"]
    print("isolated vertices:", vertices, "Delta:", delta, "ellrank:", out.splitlines()[-1])


def nullity(rows):
    pivots = {}
    for x in rows:
        while x:
            col = x.bit_length()
            if col not in pivots:
                pivots[col] = x
                break
            x ^= pivots[col]
    return len(rows)-len(pivots)


def rows(size, mask):
    # Ordering by the larger endpoint makes each leading graph a bit prefix.
    a = [0]*size
    for j in range(size):
        for i in range(j):
            if mask & 1:
                a[i] |= 1 << j
                a[j] |= 1 << i
            mask >>= 1
    return a


@cache
def transition(t, d, k):
    if t == 0:
        return Fraction(d == k)
    rise = Fraction(1, 2**d)
    ans = rise*transition(t-1, d+1, k)
    if d:
        ans += (1-rise)*transition(t-1, d-1, k)
    return ans


def perfect(k):
    assert k >= 0 and k % 2 == 0
    return prod((1-Fraction(2, 4**i) for i in range(1, k//2+1)), start=Fraction(1))


def count_completions():
    totals = [1 << comb(s, 2) for s in range(7)]
    dims = [[nullity(rows(s, x)) for x in range(totals[s])] for s in range(7)]
    perfect_counts = [ds.count(0) for ds in dims]
    checks = 0
    for s in range(7):
        counts = Counter(dims[s])
        if s % 2 == 0:
            assert Fraction(counts[0], totals[s]) == perfect(s)
        for n in range(s+1):
            t = s-n
            extensions = Counter((x % totals[n], k) for x, k in enumerate(dims[s]))
            for graph, d in enumerate(dims[n]):
                checks += 1
                for k in range(s+1):
                    prob = Fraction(extensions[graph, k]*totals[n], totals[s])
                    assert prob == transition(t, d, k)
                    assert bool(prob) == (abs(k-d) <= t and k % 2 == s % 2)
                if s % 2 == 0 and t <= d:
                    # Count all first matrices extending this graph, followed by
                    # all perfect second matrices on the actual radical dimension.
                    k = d-t
                    second = perfect_counts[k]
                    measured = Fraction(extensions[graph, k]*second, totals[s]*totals[k])
                    exact = perfect(k)/totals[n]
                    for i in range(t):
                        exact *= 1-Fraction(2**i, 2**d)
                    assert exact == measured
    print("leading graph and ambient size pairs:", checks)
    assert perfect(2)/totals[4] == Fraction(1, 128)


def marked_planes(a, b):
    """Lift every filtered isometry on the two-torsion of C_a^2 + C_b^2."""
    assert 1 < a < b and b % a == 0
    units = (a, a, b, b)
    scale = b//a

    def add(x, y, coefficient):
        return tuple((v+coefficient*w) % n for v, w, n in zip(x, y, units))

    def times(v, coefficient):
        return tuple(coefficient*w % n for w, n in zip(v, units))

    def pair(x, y):
        return (scale*(x[0]*y[1]-x[1]*y[0])+x[2]*y[3]-x[3]*y[2]) % b

    planes = [(x, y) for x, y in product(product(range(2), repeat=2), repeat=2)
              if x[0]*y[1] != x[1]*y[0]]
    checks = 0
    zero = (0, 0)
    for (x, y), (v, w), mix in product(planes, planes, product(range(2), repeat=4)):
        marks = (x+mix[:2], y+mix[2:], zero+v, zero+w)
        p, q, r, s = [tuple(bit*(n//2) for n, bit in zip(units, mark)) for mark in marks]
        p0, q0 = [tuple(c//(a//2) for c in z) for z in (p, q)]
        q0 = times(q0, pow(pair(p0, q0)//scale, -1, a))

        def orthogonal_lift(z):
            u = tuple(c//(b//2) for c in z)
            return add(add(u, p0, -pair(u, q0)//scale), q0, pair(u, p0)//scale)

        r0, s0 = orthogonal_lift(r), orthogonal_lift(s)
        s0 = times(s0, pow(pair(r0, s0), -1, b))
        lifts = (p0, q0, r0, s0)
        assert tuple(times(z, n//2) for z, n in zip(lifts, units)) == (p, q, r, s)
        assert all(times(z, n) == zero+zero for z, n in zip(lifts, units))
        assert [pair(i, j) for i, j in combinations(lifts, 2)] == [scale, 0, 0, 0, 0, 1]
        checks += 1
    assert checks == 576
    print("marked isometries lifted for plane orders", (a, b), ":", checks)


if __name__ == "__main__":
    starting_twist()
    count_completions()
    for orders in ((2, 4), (2, 8), (4, 8)):
        marked_planes(*orders)
