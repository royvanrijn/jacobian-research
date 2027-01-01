"""Read check_hypercube_bent.cpp output on stdin. All proof arithmetic is exact."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, lcm, perm, prod
from functools import cache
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
    hist, seen, pairs = Counter(), set(), Counter()
    for line in lines:
        k, size, i, j, h, l, v = map(int, line.split())
        assert 1 <= min(i, j, k) <= max(i, j, k) <= 3 and size == SIZES[k-1]
        d = 64-h-l
        assert h % 2 == l % 2 == 0 and 0 <= h <= min(l, d) and v > 0
        key = (i, j, k, h, l)
        assert key not in seen
        seen.add(key)
        if h == 0:
            assert i == k
            # Undo tie weight, then impose a common zero at the erased bit.
            w = v*size*(64-l)
            divisor = (3 if l in (0, 64) else 6)*128
            assert w % divisor == 0
            pairs[i-1, j-1, l] = w//divisor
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
    for i, j in product(I, repeat=2):
        assert sum(pairs[i, j, l] for l in range(65)) == SIZES[i]*SIZES[j]//4
        assert all(pairs[i, j, l] == pairs[j, i, l] for l in range(65))
    return counts, pairs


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
    # Each packed exponent stays strictly below the radix (8 or 16).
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


MASSES5 = (42254700000, 83091300000, 10**11, 199585, 302377)
TILTS5 = (986359, 995878, 10**6, 822350, 858479)
J = range(5)
SHELL = (3, 4)
RADII = (9, 8)
M5 = tuple(m//2 for m in SIZES) + tuple(64*comb(63, u) for u in RADII)


@cache
def flips(sides, radii, n=63):
    # Three centre distances, each opposite the word in the same slot.
    assert sum(sides) % 2 == 0
    h = sum(sides)//2
    numbers = [h-d for d in sides] + [n-h]
    assert min(numbers) >= 0
    dp = {(0, 0, 0): 1}
    for odd, count in enumerate(numbers):
        moves = []
        for step in product((0, 1), repeat=3):
            x, y, z = (bit ^ (i == odd) for i, bit in enumerate(step))
            if x != y or x == z:
                moves.append(step)
        for _ in range(count):
            nxt = Counter()
            for (a, b, c), v in dp.items():
                for x, y, z in moves:
                    if a+x <= radii[0] and b+y <= radii[1] and c+z <= radii[2]:
                        nxt[a+x, b+y, c+z] += v
            dp = nxt
    return dp.get(radii, 0)


def test_flips():
    for u, v in product(range(8), repeat=2):
        sides = (v.bit_count(), u.bit_count(), (u ^ v).bit_count())
        direct = Counter(((x ^ u).bit_count(), (y ^ v).bit_count(), z.bit_count())
                         for x, y, z in product(range(8), repeat=3) if not (x ^ z) & (y ^ z))
        for r in product(range(4), repeat=3):
            assert flips(sides, r, 3) == direct[r]


def extend(t, pairs):
    # For one shell use weight 9 or 55 relative to the linear centre.
    out = Counter(t)
    for (i, j, d), v in pairs.items():
        for x, y in product((1, -1), repeat=2):
            # Number of centres with the specified pair of Walsh signs.
            c = 16 + 2*(x+y) + (32-d)//2*x*y
            a, b = 32-4*x, 32-4*y
            for k, w in zip(SHELL, (9, 55)):
                # k as middle, then k as endpoint with j in the middle.
                z = w-(a+b-d)//2
                if 0 <= z <= d:
                    out[i, j, k] += v*c*comb(d, z)
                z = w-(b+d-a)//2
                if 0 <= z <= 63-d:
                    out[i, k, j] += v*c*comb(63-d, z)
                    out[k, i, j] += v*c*comb(63-d, z)

    # For two and three shells, complement the class-5 centres in advance.
    def adjust(d, i, j):
        return 63-d if (i == 4) != (j == 4) else d

    for i, j in product(SHELL, repeat=2):
        u, v = RADII[i-3], RADII[j-3]
        for x, y in product((28, 36), repeat=2):
            for d in (0, 32):
                mult = (64-x)*((x == y) if d == 0 else (64-y)-(x == y))
                if not mult:
                    continue
                a, b, c = adjust(x, i, 0), adjust(y, j, 0), adjust(d, i, j)
                p = mult*flips((b, a, c), (u, v, 0))
                q = mult*flips((b, c, a), (u, 0, v))
                for k in I:
                    out[i, j, k] += M5[k]*p
                    out[i, k, j] += M5[k]*q
                    out[k, i, j] += M5[k]*q
        for k in SHELL:
            for a, b, c in product((0, 32), repeat=3):
                mult = {0: 64, 32: 0, 64: 64*63, 96: 64*63*62}[a+b+c]
                if mult:
                    sides = (adjust(a, j, k), adjust(b, i, k), adjust(c, i, j))
                    out[i, j, k] += mult*flips(sides, (u, v, RADII[k-3]))
    assert all(out[i, j, k] == out[j, i, k] > 0 for i, j, k in product(J, repeat=3))
    return out


def five_rate(t):
    z = sum(m*q for m, q in zip(M5, MASSES5))
    cost = sum(Q(t[i, j, k]*MASSES5[i]*MASSES5[j]*MASSES5[k]*TILTS5[i]*TILTS5[j],
                 TILTS5[k]**2) for i, j, k in product(J, repeat=3))
    print("Five classes", M5, sum(t.values()), "Z", z, "V", cost)
    return z**3/cost


def certificate5(t, upper):
    # Coordinates are endpoint masses m_i a_i. Scale every D_i/m_i
    # by the same H to work over the integers.
    e = [16**i for i in J]
    H, S = lcm(*M5)**3, lcm(*TILTS5)
    delta = [Counter() for k in J]
    for (i, j, k), value in t.items():
        delta[k][e[i]+e[j]] += value*(H//(M5[i]*M5[j]*M5[k]))
    ell = {e[i]: S//TILTS5[i] for i in J}
    f = {0: upper.numerator*S}
    g = {0: upper.denominator*H}
    for k in J:
        f = multiply(f, delta[k])
        for h, val in multiply(g, ell).items():
            f[h+e[k]] -= val*TILTS5[k]
        g = multiply(g, delta[k])
    assert len(f) == comb(14, 4)
    keys = sorted(f)
    ids = {x: j for j, x in enumerate(keys)}

    @cache
    def terms(i, j):
        # Replace vertex j by its midpoint with i. The child polynomial
        # is f(..., 2*x_i+x_j, ..., x_j, ...) with other inputs doubled.
        rows = []
        for h in keys:
            a, b = h//e[i] % 16, h//e[j] % 16
            rows.append([(ids[h+(e[j]-e[i])*k], comb(a, k) << (10-b-k))
                         for k in range(a+1)])
        return rows

    def visit(values, vs, depth):
        visits[depth] += 1
        if min(values) >= 0:
            return
        assert depth < 110

        def edge(i, j):
            return sum((x-y)**2 for x, y in zip(vs[i], vs[j])), i, j

        _, u, v = max(edge(i, j) for j in J for i in range(j))
        for i, j in ((u, v), (v, u)):
            new = [tuple(2*x for x in col) for col in vs]
            new[j] = tuple(x+y for x, y in zip(vs[i], vs[j]))
            child = [0]*len(values)
            for value, row in zip(values, terms(i, j)):
                for index, coefficient in row:
                    child[index] += coefficient*value
            visit(child, new, depth+1)

    visits = Counter()
    metric = (3, 1, 1, 30, 40)
    visit([f[k] for k in keys], [tuple(w*(i == j) for i, w in enumerate(metric)) for j in J], 0)
    assert (sum(visits.values()), max(visits)) == (2613, 76)
    print("Degree ten", sum(visits.values()), "visits, depth", max(visits))


def thresholds(ratio):
    old_cost = sum(v*Q(160, 159)**j for j, v in enumerate(COUNTS, -2))
    old = SIZE**3 / old_cost
    # Each comparison rate is log2(base)/(2*length).
    targets = ((old, 47), (Q(2**21), 50), (ratio, 63), (Q(2**11), 25))
    for n, m, limits, minima in (
        (12, 64, (None, None, None, None), (65, 66, 70, 78)),
        (14, 128, (1827, 1485, 255, None), (116, 118, 127, 143)),
        (16, 256, (15917, 14165, 7916, None), (206, 211, 229, 263)),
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
    tables, pairs = read_counts(sys.stdin)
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
    test_flips()
    five = extend(tables[1], pairs)
    # At zero new mass the derivative of log(P) is positive iff
    # (2*endpoint + middle)/3 is less than the old mean V/Z.
    z = sum(q*m for q, m in zip(MASSES, M5))
    for k in SHELL:
        e = sum(five[k, i, j]*MASSES[i]*MASSES[j]*Q(TILTS[i]*10**6, TILTS[j]**2)
                for i, j in product(I, repeat=2))
        b = sum(five[i, j, k]*MASSES[i]*MASSES[j]*Q(TILTS[i]*TILTS[j], 10**12)
                for i, j in product(I, repeat=2))
        marginal = (2*e+b)*ratio/(3*M5[k]*z**2)
        assert Q(749, 1000) < marginal < Q(750, 1000)
    enlarged = five_rate(five)
    print("Rate", float(log_interval(enlarged, 63)[0]))
    assert log_interval(enlarged, 63)[0] > Q(21368717814, 10**11)
    assert log_interval(enlarged*Q(10**11+1, 10**11), 63)[1] < Q(21368717815, 10**11)
    assert sum(five.values()) == 12017617171428112281628402180096
    certificate5(five, enlarged*Q(10**11+1, 10**11))
    thresholds(enlarged)
