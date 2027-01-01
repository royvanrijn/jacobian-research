"""Exact arithmetic audit for BINARY_23_UPPER.md. Run with Python 3.12.

No search over codes. The graph and rank deductions are in the written proof.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

N, M = 23, 150
SIGNS = (-1, 1)
COLUMNS = range(N)


def kraw(j, distance):
    return sum((-1)**i * comb(distance, i) * comb(N - distance, j - i)
               for i in range(j + 1))


def cubic(d):
    x = N - 2*d
    return (x - 3)*(x + 5)*(x + 9)


def polynomial_checks():
    for d in range(N + 1):
        x = N - 2*d
        k1, k2, k3 = (kraw(j, d) for j in (1, 2, 3))
        assert cubic(d) == 118 + 70*k1 + 22*k2 + 6*k3
        assert (x - 3)*(x + 5) == 2*(4 + k1 + k2)
    assert [cubic(d) for d in [0, *range(10, 23, 2)]] == [
        17920, 0, -128, 0, 0, -512, -1920, -4608]
    assert [4 + kraw(1, d) + kraw(2, d) for d in (0, 10, 14, 16)] == [280, 0, 0, 24]
    assert N + (M - 1)*3 == 470 and 4*M - 280 == 320 and M - 280 == -130

    # Multiplication by the kth sign toggles bit k in a character mask.
    for k in COLUMNS:
        mask = 1 << k
        lhs = Counter()
        for level, coefficient in enumerate((4, 1, 1)):
            for subset in combinations(COLUMNS, level):
                lhs[mask ^ sum(1 << i for i in subset)] += coefficient
        rhs = Counter({0: 1, mask: 3})
        others = [i for i in COLUMNS if i != k]
        rhs.update(1 << i for i in COLUMNS)
        rhs.update(mask | (1 << i) for i in others)
        rhs.update(mask | (1 << i) | (1 << j) for i, j in combinations(others, 2))
        assert lhs == rhs  # (4) before removing the diagonal
    assert 128*(cubic(0) - 118*128) == 360448


def projections():
    # One representative for every single and pair residue modulo eight.
    for d, e, f, b, c, g in product(range(2), repeat=6):
        signs = 150 + 4*(d+e+f) - 6 + 4*(b+c+g)
        assert (-signs) % 8 == 4*((d+e+f+b+c+g) % 2)
    for b, q, r in product(range(2), repeat=3):
        sij = -2 + 4*b
        s0ij = 2*(-1)**(b+q+r)
        assert (150 + 2 + sij + 4*q + 4*r + s0ij) % 8 == 0
        assert ((150 + sij)//4 - (1+b)) % 2 == 0
        assert ((150 - 2 + 4*q)//4 - (1+q)) % 2 == 0
        assert abs(sij + s0ij) == 4*(q != r)
    for v in range(-20, 21):  # covers all displacements of sums in [-150,150]
        for sign in SIGNS:
            assert (2*sign + 8*v)**2 - 4 >= 32*v*v
    assert (M % 8)*(8 - M % 8) == 12


def budgets():
    total = M*(cubic(0) - 118*M)
    assert total == 33000
    left = {}
    for m in range(1, N+1, 2):
        # Count the forced squares by visiting all character masks of levels 1-3.
        spent = 0
        for level, price in enumerate((70, 22, 6), 1):
            for subset in combinations(COLUMNS, level):
                if sum(i >= m for i in subset) % 2 == 0:
                    spent += 4*price
        left[m] = total - spent
    assert list(left.values()) == [6848, 1472, -1344, -2368, -2368, -2112,
                                   -2368, -3904, -7488, -13888, -23872, -38208]
    assert {m: r//256 for m, r in left.items() if r >= 0} == {1: 26, 3: 5}
    for m, bound in ((1, 4), (3, 0)):
        n, budget = N - m, left[m]
        for w in range(1, budget//1120 + 1):
            assert (budget - 1120*w)//96 * (n-3) < w*comb(n-w, 3)
        for h in range(budget//96 + 1):
            for b in range(3*h//n + 1):
                if h >= b*(n-1-b):
                    assert b <= bound
    return left


def three_even():
    assert min(cost//count for cost, count in
               [(352, 1), (704, 2), (384, 3), (96, 1), (192, 2)]) == 96
    assert 20 - 1472//96 == 5
    assert not any((-128 + h) % 24 == (-128 - h) % 24 == 0 for h in range(24))
    pair = max(i for i in range(2, 151, 4) if 22*(i*i-4) <= 1472)
    triple = max(i for i in range(2, 151, 4) if 6*(i*i-4) <= 1472)
    cell = (M - 6 - 3*pair - triple + 7)//8
    capacity = max(i for i in range(1, M+1) if 40*comb(i, 2) <= 18*i*i)
    assert 3*cell - 2*(1472//256) == 32 > 2*capacity == 20


def graph_cases():
    for b in range(5):
        assert 352*(22-2*b) + 96*b*(21-b) > 6848
    for a in SIGNS:
        for weight in range(23):
            if (weight + (a == -1)) % 2 != 1:
                continue
            t = 22 - 2*weight
            assert ((470 - 2*a)//4) % 2 == (a == 1)
            assert (342 + 2*a - t*t) % 8 == 0
    assert 6848 - 96*4*(21-4) < 352
    for edges, expected in [([(0, 1), (1, 2), (2, 3), (0, 3)], 72),
                            ([(0, 1), (0, 2)], 38), ([(0, 1), (2, 3)], 40)]:
        marked = sum(sum(e in edges for e in combinations(t, 2)) % 2
                     for t in combinations(range(22), 3))
        assert marked == expected
    # For plus rows, 24c = 344 - t^2 + 4H with c odd and t divisible by four.
    for t, h in product(range(-20, 21, 4), range(12)):
        if (344 - t*t + 4*h) % 48 == 24:
            assert h % 4 == 0 and h != 0


def no_edges():
    for a, y, t in product(SIGNS, SIGNS, range(-22, 23, 2)):
        assert -130 + 2*a + 2*(a-1)*y*(t-y) == -128 + 2*(a-1)*y*t
    for p, d, l in product((-1, 0, 1), range(-2, 3), (-1, 0, 1)):
        for t_k in range(6):
            if (-32 + 2*(d + 3*l + t_k)) % 12 == 6:
                assert (t_k - 1 + d + 3*l) % 6 == 0
        if p <= 0 and d == p-1:
            assert all((v - 1 + d) % 6 for v in (-1, 0, 1))
    assert [70*((2+8*p)**2 - 4) for p in (-1, 0, 1)] == [2240, 0, 6720]
    assert 6848 - 6720 < 192
    assert (150-6-8-8)//4 > 2*((6848-4480)//256)
    assert 4480 + 42*96 > 6848 and 2240 + 44*96 + 512 > 6848
    assert [96*i + j for i, j in [(1, 1312), (2, 512), (2, 0), (3, 96)]] == [
        1408, 704, 192, 384]
    assert 96*(1+21*3) + 1024 > 6848
    e = (6848 - 96*22 - 1024)//256
    assert 76 - 2*e == 48 > (76 + 4)//2
    for y, t, u, v in product(SIGNS, range(-22, 23, 2), SIGNS, SIGNS):
        if (-32-y*t+2*u) % 12 == 0 and (-32+y*t+2*v) % 12 == 0:
            assert u == v == 1
    assert 76 + (74+2)//2 - 2*e == 86 > (M+8)//2 == 79


def two_edges():
    for qi, qj, x, y, z in product(SIGNS, repeat=5):
        bracket = (qi+x)*y + (qj+x)*z
        if bracket and bracket % 4 == 0:
            assert x == qi == qj
    assert 76 - 2*(2496//256) == 58 > 38
    # Square the norm estimate using (sqrt(A)+sqrt(B))^2 <= 2(A+B).
    assert 64*(2496*192 + 1792*704) < 30**2 * 704*192
    assert 8*4*18 == 24**2 and 24+30 < 72
    cases = 0
    for j, odd, h in [(3, 2, 38), (4, 4, 40)]:
        r = 6848 - 96*h - 352*odd
        for p, s in product((-1, 0), range(r//704 + 1)):
            if j == 3 and p == s == 0:
                continue
            left = r - 2240*abs(p) - 704*s
            if left < 0:
                continue
            assert left <= 1792
            bound = odd + 2 + 2
            assert [v for v in range(-bound, bound+1)
                    if (-32 + 2*p + v) % 12 == 6] == [2 - 2*p]
            for g, u, e in product(*(range(left//v+1) for v in (192, 384, 256))):
                if 192*g + 384*u + 256*e <= left:
                    assert 22 - j - 2*s - g - 3*u - 2*e > 2
                    cases += 1
    return cases


def relaxation():
    a = {0: 1, 10: 74, 12: 22, 14: 14, 16: 17}
    assert sum(a.values()) == 128
    dual = [sum(count*kraw(i, d) for d, count in a.items()) for i in range(24)]
    assert dual == dual[::-1]
    assert dual[:12] == [128, 0, 0, 0, 8704, 45056, 100352, 216192, 493312,
                         854016, 1146880, 1329664]
    squares = {i*i % 19 for i in range(1, 19)}
    differences = Counter((i-j) % 19 for i in squares for j in squares if i != j)
    assert len(squares) == 9 and differences == Counter({i: 4 for i in range(1, 19)})
    for s, low in enumerate([64, 32, 16, 20, 10, 5, 2, 2, 2, 2, 2], 1):
        p = sum(Fraction(count*comb(N-d, s), comb(N, s)) for d, count in a.items())
        if s <= 7:
            assert p == [64, 32, 16, Fraction(71384, 8855), Fraction(141172, 33649),
                         Fraction(239390, 100947), Fraction(379922, 245157)][s-1]
        q, r = divmod(128, low)
        assert 128*p <= q*low**2 + r*r
    totals = Counter()
    for v in [12]*19 + [11]*4:
        counts = {10: 44-v, 12: 3*v-24, 14: 44-3*v, 16: v}
        assert all(0 <= count <= a[d] for d, count in counts.items())
        for j in range(3):
            assert sum(comb(d-1, j)*p for d, p in counts.items()) == comb(22, j)*(64 >> j)
        totals.update(counts)
    assert all(totals[d] == d*count for d, count in a.items())



def even_neighbours():
    """Cubic separators for four common neighbours (including both centres)."""
    separators = {
        (12, 12, 12): (0, 64, -66, 4, -36, 17, -1, 3, 10),
        (12, 12, 16): (0, -12, -12, 12, -12, 9, -3, -4, 11),
        (16, 12, 12): (0, 36, -36, 12, -24, 9, -3, 3, 8),
        (12, 16, 16): (-24, 8, -24, 24, 24, 13, -17, -17, 24),
    }
    for (u, v, w), c in separators.items():
        d = (0, u, v, w)
        sizes = (23-(u+v+w)//2, (u+v-w)//2, (u+w-v)//2, (v+w-u)//2)
        assert sum(sizes) == 23 and min(sizes) >= 0
        # The nine orbit sums in the order used in the proof.
        def evaluate(moment):
            def power(k):
                return sum(moment((i,)*k) for i in range(4))

            def cross(k, directions):
                return sum(moment((i,)*k + (i ^ j,))
                           for i in range(4) for j in directions
                           if k == 2 or i < (i ^ j))

            terms = (moment(()), power(1), power(2), cross(1, [1]),
                     cross(1, [2, 3]), power(3), cross(2, [1]), cross(2, [2, 3]),
                     sum(moment(idx) for idx in combinations(range(4), 3)))
            return sum(a*b for a, b in zip(c, terms))

        def at(dist):
            vals = [(j-10)//2 for j in dist]
            return evaluate(lambda idx: prod(vals[i] for i in idx))

        def total(idx):
            y = sum(23-2*d[i ^ j] for i, j in combinations(idx, 2))
            return (128, 96, 72+8*y, 54+6*y)[len(idx)]

        outside = evaluate(total) - sum(at([d[i ^ j] for i in range(4)])
                                        for j in range(4))
        tests = []
        for a, b, e, f in product(*(range(n+1) for n in sizes)):
            dist = (a+b+e+f, u+a+f-b-e, v+a+e-b-f, w+a+b-e-f)
            if any(j not in (10, 12, 14, 16) for j in dist):
                continue
            if (v == 12 and any(dist[i] % 4 == dist[i ^ 1] % 4 == 0
                                for i in (0, 2))):
                continue
            tests.append(at(dist))
        assert tests and max(tests) <= 0 < outside
        print("Affine plane", d[1:], "outside total", outside,
              "individual upper bound", max(tests), "profiles", len(tests))


def difference_bounds():
    """The four split character certificates, with integer scaling."""
    # Distance coefficients, low moments, high moments, slack, operator bound.
    rows = {
        10: ((852, -1992, -420, 0), (-146, 0, -58, 86, 0),
             {(0, 10): 1392, (1, 10): 696, (2, 10): 174}, 22272, 1740),
        12: ((-136, -280, 0, 0), (0, -37, -22, -15, -22),
             {(0, 10): 45}, 1920, 270),
        14: ((5, -11, -11, 5), (-2, 0, 0, 0, 2),
             {(0, 14): 2, (1, 14): 2}, 64, 2),
        16: ((0, 0, -576, -1120), (-107, 0, -80, 388, 316),
             {(0, 14): 99, (0, 16): 198, (3, 16): 198}, 15840, 2178),
    }
    dist = (10, 12, 14, 16)
    low = ((0, 2), (1, 0), (1, 2), (2, 0), (3, 0))
    # Fractional covers of the high-degree masks by orthogonal families.
    # A family type records the number of characters in each layer.
    covers = {
        10: [(783, (1, 1, 12)), (348, (0, 1, 12)), (609, (1, 13, 0))],
        12: [(270, (11,))],
        14: [(2, (1, 9))],
        16: [(198, (15, 1, 0)), (594, (15, 0, 0)), (1386, (0, 0, 5))],
    }
    limits = []
    for w, (dc, lc, high, slack, norm) in rows.items():
        def split(i, j, a, b):
            def k(r, d, n):
                return sum((-1)**l * comb(d, l)*comb(n-d, r-l)
                           for l in range(r+1))
            return k(i, a, 23-w) * k(j, b, w)

        assert sum(cost for cost, _ in covers[w]) == norm
        for j, ((x, y), c) in enumerate(high.items()):
            assert sum(cost*counts[j] for cost, counts in covers[w]) == (
                c*comb(23-w, x)*comb(w, y))
        coef = dict(zip(dist, dc))
        def poly(a, b):
            return sum(c*split(i, j, a, b)
                       for (i, j), c in [*zip(low, lc), *high.items()])

        profiles = [(a, b) for a in range(24-w) for b in range(w//2+1)
                    if a+b in dist and a+w-b in dist]
        assert max(poly(a, b)+coef[a+b]+coef[a+w-b] for a, b in profiles) == 0
        counts = (74, 22, 14, 17)
        assert sum(c*(n-(d == w)) for d, c, n in zip(dist, dc, counts)) - poly(0, 0) == slack
        limits.append(128*(64*norm)**2 // (2*(64*norm+2*slack)**2))
    assert limits == [32, 42, 16, 42]
    print("Maximum unordered pairs per difference", limits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    polynomial_checks()
    projections()
    print("Cubic budgets by number of even columns:", budgets())
    three_even()
    graph_cases()
    no_edges()
    print("Two-edge budget tuples checked:", two_edges())
    relaxation()
    even_neighbours()
    difference_bounds()
    print("Arithmetic checks passed, including the size-128 relaxation.")
