"""Read check_hypercube_bent.cpp output on stdin. All proof arithmetic is exact."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import perm, prod
import sys

from check_hypercube import COUNTS, SIZE, ln_bounds

SIZES = (239984640, 1343913984, 3839754240)
MASSES = (422998, 830999, 1000000)
TILTS = (986342, 995871, 1000000)
I = range(3)
TRIPLES = tuple(product(I, repeat=3))
TOTALS = (943010840694623920128, 157168473449103986688,
          28215200501749696512, 5253495109417755648)
# Endpoints i <= j in lexicographic order, columns indexed by the middle.
REDUCED = (
    (2671573295, 5177774000, 8901921280),
    (8795952200, 24445230320, 47297550720),
    (20489571200, 52848942720, 136238569600),
    (22837898720, 131535348532, 260837483200),
    (50799114240, 313803628320, 782463166240),
    (121045084160, 723871861440, 2397863140720),
)


def restore(hist, i, j, k, h, l, d, count):
    # In (x,y,complement(z)), the odd-one-out counts are l,h,d, respectively.
    for (x, _), (y, _), (z, agree) in permutations(((i, l), (j, h), (k, d))):
        hist[x, y, z, agree] += count


def controls():
    # Test the minimum and tie reduction on the entire 3-cube with two
    # complement-invariant classes, against literal enumeration by agreement count.
    hist = Counter()
    direct = Counter()
    for x, y, z in product(range(8), repeat=3):
        if (x ^ z) & (y ^ z):
            continue
        i, j, k = (int(t in (0, 7)) for t in (x, y, z))
        direct[i, j, k, 3-(x ^ y).bit_count()] += 12
        h, l = (x ^ z).bit_count(), (y ^ z).bit_count()
        d = 3-h-l
        if h <= min(l, d):
            restore(hist, i, j, k, h, l, d, 6//(1+(l == h)+(d == h)))
    assert hist == direct

    # Puncturing without fixing the deleted bit need not preserve intervals.
    z, x, y = 0x5a963c66f0ccaa00, 0x4a973de045cd0189, 0x79c2a41ffe76ba32
    for word in (x, y, z):
        # No nonzero direction has affine difference (class 3).
        for v in range(1, 64):
            diff = [((word >> a) ^ (word >> (a ^ v))) & 1 for a in range(64)]
            assert any(diff[a] ^ diff[b] ^ diff[0] ^ diff[a ^ b]
                       for a, b in product(range(64), repeat=2))
        for b in range(64):
            assert abs(sum((-1)**(((word >> a) & 1)+(a & b).bit_count())
                           for a in range(64))) == 8
    assert (x ^ z) & (y ^ z) == 1 << 26


def read_counts(lines):
    hist, seen = Counter(), set()
    for line in lines:
        k, size, i, j, h, l, v = map(int, line.split())
        assert 1 <= min(i, j, k) <= max(i, j, k) <= 3 and size == SIZES[k-1]
        d = 64-h-l
        assert h % 2 == l % 2 == 0 and 0 <= h <= min(l, d) and v > 0
        key = (i, j, k, h, l)
        assert key not in seen
        seen.add(key)
        restore(hist, i-1, j-1, k-1, h, l, d, v*size)
    assert len(seen) == 1811
    assert all(v % 12 == 0 for v in hist.values())
    counts = []
    for s, total in enumerate(TOTALS):
        divisor = 12 * 2**s * perm(64, s)
        t = Counter()
        for (i, j, k, d), v in hist.items():
            t[i, j, k] += v*perm(d, s)
        assert all(t[x] > 0 and t[x] % divisor == 0 for x in TRIPLES)
        t = {x: t[x]//divisor for x in TRIPLES}
        assert sum(t.values()) == total
        assert all(t[i, j, k] == t[j, i, k] for i, j, k in TRIPLES)
        counts.append(t)
    for row, (i, j) in zip(REDUCED, ((i, j) for i in I for j in I if i <= j)):
        assert all(counts[1][i, j, k] == 23998464*row[k] for k in I)
    return counts


def log_interval(ratio, n):
    exponent = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    if ratio < 2**exponent:
        exponent -= 1
    a, b = ln_bounds(ratio / 2**exponent)
    c, d = ln_bounds(Q(2))
    return (exponent+a/d)/(2*n), (exponent+b/c)/(2*n)


def witness(t, s, q, r):
    mass = sum(a*(m >> s) for a, m in zip(q, SIZES))
    cost = sum(Q(t[i, j, k]*q[i]*q[j]*q[k]*r[i]*r[j], r[k]**2)
               for i, j, k in TRIPLES)
    return mass**3 / cost


def multiply(f, g):
    # Homogeneous monomials use base-eight exponents. Total degree at most six.
    h = Counter()
    for i, v in f.items():
        for j, w in g.items():
            h[i+j] += v*w
    return h


def positive(columns, t, upper):
    """Test coefficients after substituting a = columns times nonnegative variables."""
    m = [n//2 for n in SIZES]
    x = [{8**j: col[i] for j, col in enumerate(columns)} for i in I]
    d = [Counter() for _ in I]
    for i, j in product(I, repeat=2):
        for key, v in multiply(x[i], x[j]).items():
            for k in I:
                d[k][key] += t[i, j, k]*v
    # Clear all denominators in upper - L * sum m_i^2 a_i r_i / D_i.
    scale = prod(TILTS)
    ell = {8**j: sum(m[i]*col[i]*(scale//TILTS[i]) for i in I)
           for j, col in enumerate(columns)}
    cubic_product = multiply(multiply(d[0], d[1]), d[2])
    poly = Counter({k: v*upper.numerator*scale for k, v in cubic_product.items()})
    for i in I:
        term = multiply(multiply(ell, x[i]), multiply(d[i-1], d[i-2]))
        for k, v in term.items():
            poly[k] -= v*upper.denominator*m[i]**2*TILTS[i]
    return min(poly.values()) >= 0


def certify(t, upper):
    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    todo = [(0, ((1, 0, 0), (0, 1, 0), (0, 0, 1)))]
    visits = Counter()
    while todo:
        depth, cols = todo.pop()
        visits[depth] += 1
        if positive(cols, t, upper):
            continue
        assert depth < 16
        a, b, c = cols
        e, f, g = add(a, b), add(b, c), add(c, a)
        for child in ((add(a, a), e, g), (add(b, b), e, f), (add(c, c), f, g), (e, f, g)):
            todo.append((depth+1, child))
    assert sum(visits.values()) == 189 and max(visits) == 16


def thresholds(ratio):
    old_cost = sum(v*Q(160, 159)**j for j, v in enumerate(COUNTS, -2))
    old = SIZE**3 / old_cost
    # Each comparison rate is log2(base)/(2*length).
    targets = ((old, 47), (Q(2**21), 50), (ratio, 63), (Q(2**11), 25))
    for n, m, limits, minima in (
        (12, 64, (None, None, None, None), (65, 66, 70, 78)),
        (14, 128, (1827, 1485, 257, None), (116, 118, 127, 143)),
        (16, 256, (15917, 14165, 7928, None), (206, 211, 229, 263)),
    ):
        for (base, length), limit, minimum in zip(targets, limits, minima):
            def passes(size, bad):
                return Q(size**3, 2*size**2-size+2*bad)**length > base**n
            assert passes(minimum, 0) and not passes(minimum-1, 0)
            if limit is None:
                assert not passes(m, 0)
            else:
                assert passes(m, limit) and not passes(m, limit+1)
        print(n, m, "limits", limits, "minimum sizes", minima)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    controls()
    tables = read_counts(sys.stdin)
    for s, (t, q, r, digits) in enumerate(zip(
            tables,
            ((423435, 832668, 1000000), MASSES, (513780, 854873, 1000000), (580183, 873383, 1000000)),
            ((1, 1, 1), TILTS, (982980, 994774, 1000000), (980073, 993822, 1000000)),
            (21358334282, 21367980292, 21290996855, 21168543761))):
        lo, hi = log_interval(witness(t, s, q, r), 64-s)
        assert Q(digits, 10**11) < lo < hi < Q(digits+1, 10**11)
        print(64-s, sum(t.values()), "rate", float(lo))
    ratio = witness(tables[1], 1, MASSES, TILTS)
    upper = ratio * Q(10**11+1, 10**11)
    certify(tables[1], upper)
    assert log_interval(upper, 63)[1] < Q(21367980293, 10**11)
    print("Certified ratio", ratio)
    thresholds(ratio)
