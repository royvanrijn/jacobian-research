"""Exact checks for ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md. Standard library."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from verify_threefold_tensor import rational, spectrum


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def scale(self, factor):
        assert factor >= 0
        return Interval(self.lo * factor, self.hi * factor)

    def positive(self):
        assert self.hi < 0 or self.lo > 0, self
        return self.lo > 0

    def between(self, left, right):
        assert Q(left) < self.lo <= self.hi < Q(right), self


ZERO = Interval(Q(0), Q(0))
SCALE = 10**20


def enclose(low, high):
    return Interval(Q(low * SCALE // 1, SCALE), Q(-(-high * SCALE // 1), SCALE))


def small_log(x):
    # log(x) = 2 atanh(t), majorize the tail by a geometric series.
    assert 1 <= x <= 2
    t = Q(x - 1, x + 1)
    partial = sum(2 * t**i / i for i in range(1, 44, 2))
    return enclose(partial, partial + 2 * t**45 / (45 * (1 - t*t)))


LOG2 = small_log(2)


@cache
def log(x):
    assert x >= 1
    j = 0
    while x >= 2:
        x = Q(x, 2)
        j += 1
    return LOG2.scale(j) + small_log(x)


def atan_reciprocal(n):
    partial = sum(Q((-1)**j, (2*j + 1) * n**(2*j + 1)) for j in range(20))
    return enclose(partial, partial + Q(1, 41 * n**41))


def constants():
    # Machin's identity with alternating series bounds.
    pi = atan_reciprocal(5).scale(16) - atan_reciprocal(239).scale(4)
    log_pi = Interval(log(pi.lo).lo, log(pi.hi).hi)
    # Trapezoidal error for 1/x on [k,k+1] is in [0,1/(6k^3)].
    # From n to infinity the sum is below 1/n^2.
    n = 100000
    floor_sum = sum(SCALE // j for j in range(1, n + 1))
    harmonic = Interval(Q(floor_sum, SCALE), Q(floor_sum + n, SCALE))
    gamma = harmonic - log(n) - Interval(Q(1, 2*n), Q(1, 2*n) + Q(1, n*n))
    gamma.between("0.577215664", "0.577215666")
    pi.between("3.141592653", "3.141592654")
    return (log(4) + log_pi + gamma + Interval(Q(1), Q(1)),
            log(8) + log_pi + gamma + pi.scale(Q(1, 2)))


UNCONDITIONAL, ERH = constants()


@cache
def weight(l, f, erh=True):
    if f is None:  # limiting degree infinity
        return ZERO
    n = l**f
    if erh:
        root = isqrt(n * SCALE**2)
        return Interval(2 * log(l).lo * SCALE / (root + 1 - SCALE),
                        2 * log(l).hi * SCALE / (root - SCALE))
    partial = sum(Q(1, n**j + 1) for j in range(1, 33))
    return enclose(4 * log(l).lo * partial,
                   4 * log(l).hi * (partial + Q(1, (n-1) * n**32)))


def primes(a, b):
    return [p for p in range(a, b+1) if p >= 2
            and all(p % j for j in range(2, isqrt(p)+1))]


def check_quadratics():
    # P(s)=s^2+u*s+v. Check the claimed ratio by clearing denominators
    # and using polynomial arithmetic in Q[s]/P.
    for u, v, m, n, d in [(1, -1, 1, 0, 1), (0, -2, 6, -1, 17),
                           (-1, -1, 17, -4, 41), (0, -3, 8, -2, 13)]:
        def mul(x, y):
            a, b = x
            c, e = y
            return a*c - v*b*e, a*e + b*c - u*b*e

        def sub(x, y):
            return x[0] - y[0], x[1] - y[1]

        r = (Q(1-u, 1-u+v), Q(-1, 1-u+v))
        conjugate = (r[0] - u*r[1], -r[1])
        assert mul(r, (1, 1)) == (1, 0)
        h = sub(sub((1, 0), r), conjugate)
        den = sub(mul(conjugate, h), mul(r, r))
        assert den != (0, 0)
        assert mul((Q(m, d), Q(n, d)), den) == (-v-4, -u)


def even_order(l, k):
    # Recurrence for y^(2j)+y^(-2j) with y^2+y^(-2)=2-k/l.
    t = 2 - Q(k, l)
    if t.denominator != 1 or abs(t) > 2:
        return None
    a, b = 2, t
    for j in range(1, 7):
        if b == 2:
            return 2*j  # largest choice over both signs of y
        a, b = b, t*b - a
    raise AssertionError((l, k))


def check_boundary():
    gap = log(359).scale(Q(11, 12)) - ERH
    ram = weight(359, 2).scale(Q(1, 12))
    gap.between("0.02086210", "0.02086211")
    ram.between("0.00273897", "0.00273898")
    for l, f, low in [(2, 12, 2200467), (3, 8, 2746530), (5, 6, 2595867)]:
        weight(l, f).between(Q(low, 10**8), Q(low+1, 10**8))
        assert (weight(l, f) - gap).positive()
    (ram + weight(3, 12) + weight(5, 8)).between("0.010915", "0.010916")

    assert (ram + weight(3, 12) + weight(5, 8) + weight(7, 6) - gap).positive()
    assert weight(7, 6).lo > Q("0.01137")
    degrees = [1, 2, 3, 4, 6, 8, 12, None]

    def passes(fs):
        w = sum((weight(l, f) for l, f in zip((2, 3, 5), fs)), ram)
        return (gap - w).positive()

    allowed = {(None, f3, f5) for f3 in (12, None) for f5 in (8, 12, None)}
    assert {fs for fs in product(degrees, repeat=3) if passes(fs)} == allowed
    for toric, count in [(False, 648), (True, 1320)]:
        options = []
        for l in (2, 3, 5):
            assert [even_order(l, j*l) for j in range(5)] == [2, 12, 8, 6, 4]
            ks = list(range(4*l+1))
            if toric:
                ks.extend([(l+1)**2, -(l-1)**2])
            options.append({k: even_order(l, k) for k in ks})
        kept = [ks for ks in product(*options)
                if tuple(row[k] for row, k in zip(options, ks)) in allowed]
        assert len(kept) == count
        assert {k[0] for k in kept} == ({1, 3, 5, 7, 9, -1} if toric else {1, 3, 5, 7})
        print(count, "triples including rank two" if toric else "good triples")


def check_simultaneous_example():
    p = 16921
    assert primes(p, p) == [p] and (p-1) % 24 == 0
    for l, y, f in [(2, 911, 4230), (3, 1702, 8460), (5, 3522, 8460)]:
        assert pow(-l, (p-1)//2, p) == pow(y, (p-1)//2, p) == 1
        assert (l * (y + pow(y, -1, p))**2 - (4*l-1)) % p == 0
        assert next(n for n in range(1, p) if pow(y, n, p) == 1) == f
        # Directly recover the three reciprocal traces and the six distinct roots.
        alpha = next(x for x in range(p) if (x*x+l) % p == 0)
        roots = {sign*alpha*factor % p for sign in (-1, 1)
                 for factor in (1, y, pow(y, -1, p))}
        assert len(roots) == 6
        assert {(r + l*pow(r, -1, p)) % p for r in roots} == {0, 1, p-1}
    print("p = 16921, k = 1 at 2, 3, 5: orders 4230, 8460, 8460")


def check_square_classes():
    # Direct solution of (4), compared with the three quadratic characters.
    missed = []
    for p in primes(23, 3000):
        if p % 24 not in (1, 23):
            continue
        squares = {i*i % p for i in range(p)}
        lhs = {(t-2)**2 % p for t in squares}
        good = {k for k in (1, 3, 5, 7, 9, -1) if (4-k*pow(2, -1, p)) % p in lhs}
        assert 3 in lhs  # k=l at 3 and 5
        if p % 24 == 23:
            assert -1 in good
            continue
        x, y = (next(i for i in range(p) if i*i % p == a) for a in (2, 3))
        fail = {5, 7} <= squares and all(
            t % p not in squares for t in (x, 2+pow(x, -1, p), 2+y*pow(x, -1, p)))
        assert fail == (not good)
        if fail:
            missed.append(p)
    assert missed == [1129]
    print("square-class failures for p = 1 mod 24 through 3000:", missed)


def survivors(threshold, erh, include_ramified=True, *, bound=599):
    kept = []
    for q in primes(127, bound):
        for n in (2, 3, 4, 5, 6, 7, 8, 12):
            if q % n not in (1, n-1) or (n >= 7 and q % n == 1):
                continue
            if n > 2 and n % 2 == 0 and q % (2*n) not in (1, 2*n-1):
                continue
            gap = log(q).scale(Q(n-1, n)) - threshold
            if include_ramified and n > 2 and q % n == n-1:
                gap = gap - weight(q, 2, erh).scale(Q(1, n))
            if gap.positive():
                kept.append((q, n))
    return kept


def curve_test(h, roots):
    # Recover fixed points by subgroup Riemann-Hurwitz, then the numbers
    # of orbits with each exact stabilizer. A cyclic cover cannot branch once.
    fixed, orbits = {}, {}
    for d in range(2, h + 1):
        if h % d:
            continue
        twice_genus = sum(c for z, c in roots.items() if z % d == 0)
        assert twice_genus % 2 == 0
        ram = 4 - d * (twice_genus - 2)
        phi = sum(gcd(j, d) == 1 for j in range(1, d))
        ram -= sum(fixed[d // gcd(j, d)] for j in range(1, d) if gcd(j, d) > 1)
        assert ram % phi == 0
        fixed[d] = ram // phi
    if h == 12 and len(roots) == 6 and all(gcd(z, h) > 1 for z in roots):
        assert (fixed[2], fixed[3], fixed[4]) == (0, 2, 2)
    for d in reversed(fixed):
        points = fixed[d] - sum(c * (h // e) for e, c in orbits.items() if e % d == 0)
        if points < 0 or points % (h // d):
            return False
        orbits[d] = points // (h // d)
    if sum(orbits.values()) == 1:
        assert (h, orbits) in [(5, {5: 1}), (6, {6: 0, 3: 1, 2: 0})]
        return False
    return True


@cache
def phi_at_one(d):
    # At X=1, (X^d-1)/(X-1) is d and is the product over nontrivial divisors.
    if d == 1:
        return 0
    rest = prod(phi_at_one(e) for e in range(2, d) if d % e == 0)
    assert d % rest == 0
    return d // rest


def inertia_at_one(orders):
    result = 1
    for d, count in Counter(orders).items():
        degree = sum(gcd(j, d) == 1 for j in range(1, d+1))
        assert count % degree == 0
        result *= phi_at_one(d) ** (count // degree)
    return result


def check_geometry():
    shapes, smooth, values = {}, set(), {}
    assert [(g, f) for g in range(4) for f in range(5)
            if 4 == 5*(2*g-2) + 4*f] == [(1, 1)]
    for h in range(1, 31):
        for x, y in product(range(h), repeat=2):
            m, n = h // gcd(h, x), h // gcd(h, y)
            if n < 4 or gcd(h, x, y) != 1:
                continue
            roots = spectrum(h, x, y)
            if not rational(h, roots):
                continue
            orders = tuple(sorted(h // gcd(h, z) for z in roots.elements()))
            assert shapes.setdefault((m, n), orders) == orders
            values[m, n] = inertia_at_one(orders)
            if h % 5 == 0:
                # The order-five subgroup sees the same single branch even at h=10.
                restricted = Counter(z % 5 for z in roots.elements())
                assert restricted[0] == 2 and not curve_test(5, restricted)
            if curve_test(h, roots):
                smooth.add((m, n))
            if n >= 7 or (m, n) == (4, 6):
                assert len(roots) == 6 and all((-z) % h in roots and 2*z % h for z in roots)
                # Odd inverse action modulo n (modulo 12 for n=6) inverts
                # every label modulo the full inertia order, including h=14.
                modulus = 12 if n == 6 else n
                for a in range(1, 2*h, 2):
                    if (a+1) % modulus == 0:
                        assert (a+1) % h == 0
    assert shapes == {
        (1, 4): (1, 1, 4, 4, 4, 4), (2, 4): (2, 2, 4, 4, 4, 4),
        (3, 4): (3, 3, 12, 12, 12, 12), (4, 4): (1, 1, 2, 2, 4, 4),
        (6, 4): (6, 6, 12, 12, 12, 12),
        (5, 5): (1, 1, 5, 5, 5, 5), (10, 5): (2, 2, 10, 10, 10, 10),
        (1, 6): (1, 1, 6, 6, 6, 6), (2, 6): (2, 2, 3, 3, 3, 3),
        (3, 6): (2, 2, 3, 3, 6, 6), (4, 6): (4, 4, 12, 12, 12, 12),
        (6, 6): (1, 1, 3, 3, 6, 6), (7, 7): (7,)*6, (14, 7): (14,)*6,
        (4, 8): (4, 4, 8, 8, 8, 8), (4, 12): (3, 3, 4, 4, 6, 6)}
    assert smooth == {(1, 4), (2, 4), (6, 4), (4, 6), (7, 7), (14, 7), (4, 8)}
    assert [values[m, 4] for m in (1, 2, 3, 4, 6)] == [0, 16, 3, 0, 1]
    assert [values[pair] for pair in [(7, 7), (14, 7), (4, 8), (4, 6)]] == [7, 1, 4, 2]
    assert {pair for pair in smooth if values[pair] % 3 == 0} == {(1, 4)}
    assert inertia_at_one((9,)*6) == 3
    print("order pairs with n >= 4 passing the curve tests:", sorted(smooth))
    print("with inertia-fixed three-torsion: (1, 4)")


def check_split_four(q):
    # q*t^2 = a^2*b and |b| = q imply |t|^2 = a^2. Enumerate all t
    # on this circle, then require that the resulting b is integral.
    assert q % 12 == 1
    bound = isqrt(4*q)
    for a in range(-bound, bound+1):
        if (1+q-a) % 3:
            continue
        assert a != 0
        traces = set()
        for x in range(-abs(a), abs(a)+1):
            y = isqrt(a*a-x*x)
            if x*x+y*y != a*a:
                continue
            if q*(x*x-y*y) % (a*a) == 0 and 2*q*x*y % (a*a) == 0:
                traces.update([(x, y), (x, -y)])
        assert traces == {(a, 0), (-a, 0), (0, a), (0, -a)}


def check_torsion_ranges():
    for erh, threshold, lo, hi, first, last in [
            (False, UNCONDITIONAL, "239.28", "239.29", 241, 257),
            (True, ERH, "1290.66", "1290.67", 1297, 1303)]:
        cutoff = threshold.scale(Q(4, 3))
        assert (cutoff - log(Q(lo))).positive() and (log(Q(hi)) - cutoff).positive()
        assert (threshold - log(last).scale(Q(2, 3))).positive()
        pairs = [(q, n) for q, n in survivors(threshold, erh, False, bound=last) if n <= 4]
        assert pairs == [(first, 4), (last, 4)]
        check_split_four(first)
        gap = log(first).scale(Q(3, 4)) - threshold
        bonus = weight(first, 1, erh).scale(Q(1, 4))
        if erh:
            gap.between("0.00367", "0.00368")
            bonus.between("0.10235", "0.10236")
        else:
            gap.between("0.00535", "0.00536")
            bonus.between("0.02275", "0.02276")
        assert (bonus - gap).positive()
        # At 257 allow even maximal weight. At 1303 inverse action gives f=2.
        assert last % 8 == (7 if erh else 1)
        margin = log(last).scale(Q(3, 4)) - threshold
        margin -= weight(last, 2 if erh else 1, erh).scale(Q(1, 4))
        assert margin.lo > Q("0.00438" if erh else "0.03197")
        print("three-torsion", "with ERH" if erh else "without ERH",
              "first pairs before and after the ramified weight:", *pairs)


def check_geometric_ranges(base):
    pairs = survivors(ERH, True, False, bound=661)
    assert pairs == base + [(601, 7), (607, 8), (643, 7), (647, 6),
                            (647, 12), (659, 6), (661, 6)]
    assert survivors(UNCONDITIONAL, False, False, bound=157) == [(127, 8), (139, 7), (157, 6)]
    sixth = ERH.scale(Q(6, 5))
    assert (sixth - log(Q("630.56"))).positive() and (log(Q("630.57")) - sixth).positive()
    assert primes(631, 646) == [631, 641, 643]
    margin = log(647).scale(Q(5, 6)) - ERH - weight(647, 2).scale(Q(1, 6))
    margin.between("0.01809", "0.01810")
    assert all((q+1) % n == 0 for q, n in pairs if n >= 7)
    assert [(q, n) for q, n in pairs if n != 12][0] == (479, 8)
    assert [(q, n) for q, n in pairs if n < 7] == [(647, 6), (659, 6), (661, 6)]
    assert [q % 12 for q in (647, 659, 661)] == [11, 11, 1]
    print("first ERH pairs for smooth, no superspecial fibre, both: (479,8), (647,6), (661,6)")


def check_ranges():
    def threshold(f, bound=5, erh=True):
        return sum((weight(l, f, erh) for l in primes(2, bound)),
                   ERH if erh else UNCONDITIONAL)

    def bracket(test, a, b):
        assert (test - log(Q(a))).positive() and (log(Q(b)) - test).positive()

    base = survivors(ERH, True, False)
    assert base == [(359, 12), (383, 12), (431, 12), (479, 8),
                    (479, 12), (503, 12), (587, 7), (599, 12)]
    assert survivors(ERH + weight(2, 12), True) == base[1:]
    three, nine = threshold(6), threshold(6, 23)
    bracket(three, "293.15", "293.16")
    bracket(nine, "299.02", "299.04")
    bracket(log(503).scale(Q(11, 12)), "299.52", "299.54")
    bracket(nine + weight(503, 2).scale(Q(1, 12)), "299.64", "299.65")
    assert survivors(three, True) == [(503, 12), (599, 12)]
    assert survivors(nine, True, False) == [(503, 12), (599, 12)]
    assert survivors(nine, True) == [(599, 12)]
    sign = threshold(2, erh=False)
    bracket(sign, "281.75", "281.76")
    assert survivors(sign, False) == [(479, 12), (503, 12), (599, 12)]
    assert (sign - log(470).scale(Q(11, 12))).positive()
    assert prod([19, 23, 29]) == 12673 and 12673**11 < 5777**12
    assert (threshold(2) - log(5777)).positive()
    assert 901**5 < 290**6
    for q in [17, 53]:
        assert all(q % n != n-1 for n in (7, 8, 12))
    check_geometric_ranges(base)
    print("ERH real term through 599:", base)
    print("first pairs with non-even spectra through 5 and 23:",
          survivors(three, True)[0], survivors(nine, True)[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_quadratics()
    check_boundary()
    check_simultaneous_example()
    check_square_classes()
    check_geometry()
    check_ranges()
    check_torsion_ranges()
