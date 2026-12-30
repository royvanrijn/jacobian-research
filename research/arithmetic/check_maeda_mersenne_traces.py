"""Mersenne trace bounds. CPython 3.12.3, python-flint 0.9.0."""
from collections import Counter
from math import isqrt

from flint import fmpz, fmpz_mat, fmpz_poly, nmod_mat, nmod_poly

from check_buzzard_fields import fourier_square, isolate, reduce_poly, require, valuation
from check_maeda_intermediate import factors


def eisenstein(limit, power, multiple):
    a = [1]+[0]*limit
    for i in range(1, limit+1):
        t = multiple*i**power
        for j in range(i, limit+1, i):
            a[j] += t
    return a


def dimension(k):
    return max(0, (k-6*(k//2 % 2))//12)


def residual(p, last):
    """Build the modular Fourier data just once for all input weights."""
    require(p > 3 and fmpz(p).is_prime(), "residual prime")
    limit = last//6
    a, b = [nmod_poly([v % p for v in eisenstein(limit, e, c)], p)
            for e, c in ((3, 240), (5, -504))]
    cube = a**3
    ratio = ((cube-b*b)/1728).mul_low(cube.inverse_series_trunc(limit+1), limit+1)

    def polynomial(k):
        require(2 <= k <= last and k % 2 == 0, "weight range")
        d = dimension(k)
        if not d:
            return nmod_poly([1], p)
        e, n = k//2 % 2, 2*d+1
        g = a.pow_trunc((k-6*e)//4, n)
        if e:
            g = g.mul_low(b, n)
        correction = pow(2, k-1, p)
        basis, images = [], []
        for j in range(1, d+1):
            g = g.mul_low(ratio, n)
            row = list(map(int, g.coeffs()))
            row += [0]*(n-len(row))
            require(not any(row[:j]) and row[j] == 1, "unit triangular basis")
            basis.append(row[1:d+1])
            y = row[2::2]
            for i in range(2, d+1, 2):
                y[i-1] = (y[i-1]+correction*row[i//2]) % p
            images.append(y)
        return nmod_mat(basis, p).solve(nmod_mat(images, p)).charpoly()

    def counts(k):
        f = polynomial(k)
        require(f.degree() == dimension(k), "degree")
        if k in (22, 24, 26, 94, 382):
            g = fourier_square(k, dimension(k), k).charpoly()
            require(f == nmod_poly([int(x % p) for x in g.coeffs()], p), "integral check")
        result = Counter()
        for h, e in factors(f, p):
            if h.degree() > 1:
                result[h.degree()] += e
        return result

    return counts


def loss(counts):
    return sum((n-1)*e for n, e in counts.items())


def period():
    p = 2039
    counts = residual(p, p+1)
    seed = {w: counts(w) for w in range(2, p+2, 2)}
    cycle = Counter()
    for r in range(0, p-1, 2):
        cycle.update(seed[r+2])
        cycle.update(seed[p+1-r])
    require((sum(loss(seed[w]) for w in range(4, p, 2)), loss(seed[p+1]),
             loss(cycle)) == (81151, 151, 162453), "period loss")
    large = sum(j*n for j, n in cycle.items() if j >= 64)
    require(large == 65116 and max(cycle) == 165 and cycle[165] == 2, "large factors")
    delta = (p*p-1)//2
    step = delta//12
    require(step == 173230 and delta == 12*step and 8*large > 3*step, "period")
    print("p =", p, "dimension step", step, "factor count step", step-loss(cycle),
          "mass in degrees >= 64", large)

    def factor_count(k):
        periods, tail = divmod(k-2, delta)
        gain = periods*loss(cycle)
        while tail >= p+1:
            r = tail % (p-1)
            gain += loss(seed[r+2])+loss(seed[p+1-r])
            tail -= p+1
        return dimension(k)-gain-loss(seed[tail+2])

    for m, expected in ((19, 32595), (23, 521611), (29, 33399924)):
        d = 2**m-1
        require(factor_count(12*d+10) == expected and 16*expected < d, "initial exponents")
        print("m =", m, "residual factor count", expected)
    require(16*step**2 < (step-16*(step-loss(cycle)))*(2**31-1), "tail inequality")


def controls():
    # Compare every nonlinear multiplicity directly for several small primes.
    for p in (5, 11, 17, 29):
        counts = residual(p, 1000)
        rows = {k: counts(k) for k in range(2, 1001, 2)}
        for k in range(p+3, 1001, 2):
            r = (k-2) % (p-1)
            require(rows[k] == rows[k-p-1]+rows[r+2]+rows[p+1-r], "recursion")
    x = nmod_poly([0, 1], 7)
    require(loss(Counter({2: 3})) == 3 and
            {h.degree(): a for h, a in factors(x*(x*x+1)**3, 7)} == {1: 1, 2: 3},
            "multiple residual factors")
    require(dimension(2) == dimension(14) == 0 and dimension(26) == 1, "boundary weights")


K, D = 382, 31
INDICES = (2, 3, 5)


def operators():
    n = 5*D+1
    a, b = [fmpz_poly(eisenstein(n-1, e, c)) for e, c in ((3, 240), (5, -504))]
    cube = (a**3).truncate(n)
    delta, rem = divmod(cube-(b*b).truncate(n), fmpz_poly([1728]))
    require(not rem and delta[1] == 1, "Delta")
    fs = [(a*b).truncate(n)]
    for i in range(D-1):
        fs.append((fs[-1]*cube).truncate(n))
    fs.reverse()
    power = fmpz_poly([1])
    for i in range(D):
        power = (power*delta).truncate(n)
        fs[i] = (fs[i]*power).truncate(n)
    base = fmpz_mat([[f[i] for f in fs] for i in range(1, D+1)])
    require(base.det() == 1, "cusp basis")
    inv = base.inv(integer=True)
    ops = [inv*fmpz_mat([[f[p*i]+(p**(K-1)*f[i//p] if i % p == 0 else 0)
                          for f in fs] for i in range(1, D+1)]) for p in INDICES]
    require(ops[0] == fourier_square(K, D, K), "T2 comparison")
    require(all(t*ops[0] == ops[0]*t for t in ops), "commutation")
    return ops


def tr(a):
    return sum(a.entries()[::D+1])


def numerators(ops):
    f = ops[0].charpoly()
    eye = fmpz_mat([[int(i == j) for j in range(D)] for i in range(D)])
    matrix = eye
    coeffs = [[] for _ in ops]
    for i in reversed(range(D)):
        for t, row in zip(ops, coeffs):
            row.append(tr(matrix*t))
        matrix = matrix*ops[0]+f[i]*eye
    require(matrix == 0*eye, "adjugate identity")
    nums = [fmpz_poly(row[::-1]) for row in coeffs]
    x = fmpz_poly([0, 1])
    require(nums[0] == x*f.derivative()-D*f, "T2 numerator")
    return f, nums


def scaled(poly, s, shift):
    row = []
    for i, a in enumerate(poly.coeffs()):
        u = s*i-shift
        require(valuation(a)+u >= 0, "integral scaling")
        row.append(int(a) << u if u >= 0 else int(a) >> -u)
    return fmpz_poly(row)


def slopes(f, nums, bits):
    out = []
    x = fmpz_poly([0, 1])
    for s in range(4*D+2):
        vs = [valuation(c)+s*i for i, c in enumerate(f.coeffs())]
        u = min(vs)
        first = vs.index(u)
        last = D-vs[::-1].index(u)
        if last == first:
            continue
        a = scaled(f, s, u)
        g = isolate(a, D-last, D-first, D, bits)
        t = g.degree()
        h, rem = divmod(a, g)
        require(not reduce_poly(rem, bits), "slope division")
        # Invert the cofactor in the monic quotient.
        inv = fmpz_poly([1])
        for _ in range(3):
            if not reduce_poly((h*inv-1) % g, 1):
                break
            inv = reduce_poly((inv*x) % g, 1)
        j = 1
        while j < bits:
            j = min(2*j, bits)
            inv = reduce_poly((inv*(2-h*inv)) % g, j)
        require(not reduce_poly((h*inv-1) % g, bits), "slope inverse")
        row = tuple(int(((scaled(b, s, u-s)*inv) % g)[t-1]) % (1 << bits) for b in nums)
        require((row[0]+(int(g[t-1]) << s)) % (1 << bits) == 0, "slope sum")
        out.append((s, t, row))
    return out


def subsets(data):
    require([t for _, t, _ in data] == [2]*15+[1], "slope lengths")
    records = [(1, data[-1][2])]
    for _, _, row in data[:-1]:
        records += [(r+2, tuple(x+y for x, y in zip(v, row))) for r, v in records]
    return records[:-1]


def interval(r, total, j):
    a = isqrt(4*r*r*j**(K-1))
    b = isqrt(4*(D-r)**2*j**(K-1))
    return max(-a, total-b), min(a, total+b)


def hits(v, h, bounds):
    low, high = bounds
    return low+(v-low) % (1 << h) <= high


def certificate():
    ops = operators()
    bits = 455
    data = slopes(*numerators(ops), bits)
    totals = [int(tr(t)) for t in ops]
    require(all((sum(row[i] for _, _, row in data)-total) % (1 << bits) == 0
                for i, total in enumerate(totals)), "total traces")
    require(all(valuation(row[0]) == s+int(i == 7) for i, (s, _, row) in enumerate(data)),
            "leading bits")
    records = subsets(data)
    require(len(records) == 32767 and len({v[0] % 2**126 for _, v in records}) == 32767,
            "all proper odd subsets")
    lists, relaxed = [], []
    for i, (j, h) in enumerate(zip(INDICES, (200, 310, 455))):
        bounds = {r: interval(r, totals[i], j) for r in range(1, D, 2)}
        for out, precision in ((lists, h), (relaxed, h-1)):
            out.append({a for a, (r, v) in enumerate(records)
                        if hits(v[i], precision, bounds[r])})
    a, b, c = lists
    sizes = [len(t) for t in (a, b, c, a & b, a & c, b & c, a & b & c)]
    require(sizes == [2245, 6028, 234, 419, 15, 35, 0], "joint counts")
    common = set.intersection(*[{records[i][0] for i in t} for t in (a & b, a & c, b & c)])
    require(common == {11, 13, 15, 17, 21}, "common ranks")
    smaller = [len(relaxed[0] & b & c), len(a & relaxed[1] & c), len(a & b & relaxed[2])]
    require(smaller == [3, 6, 6], "one fewer digit")
    print("k = 382 counts", sizes, "one fewer digit", smaller)
    for v in range(8):
        for low, high in ((-5, -2), (-10, 4), (3, 3), (2, 1)):
            require(hits(v, 3, (low, high)) ==
                    any(u % 8 == v for u in range(low, high+1)), "interval endpoints")
    bad = [*data[:-1], (125, 2, data[-1][2])]
    try:
        subsets(bad)
    except ArithmeticError:
        return
    raise ArithmeticError("accepted corrupted singleton")


def edge_sums(bits):
    f = fourier_square(94, 7, 94).charpoly()
    modulus = 1 << bits
    rows = []
    for s, left, right in ((6, 0, 2), (14, 2, 4), (23, 4, 6), (29, 6, 7)):
        u = min(valuation(a)+s*i for i, a in enumerate(f.coeffs()))
        g = isolate(scaled(f, s, u), left, right, 7, bits)
        rows.append((-int(g[g.degree()-1]), int(g[0])))
    # Work with unit roots before restoring the powers of two.
    (a, u), (b, v), (c, w), (z, _) = rows
    t, y = a*c, w*a*a+u*c*c-4*u*w
    require(t % 2 and y % 2 == 0, "matching quadratic")
    m = 0
    for i in range(1, bits):
        m += (m*m-t*m+y) % (1 << (i+1))
    require((m*m-t*m+y) % modulus == 0, "matching lift")
    sums = [u << 12, w << 46, a*b << 20, b*c << 37, z*a << 35, z*b << 43,
            z*c << 52, m << 29, (t-m) << 29]
    require((sum(sums)+(v << 28)-f[5]) % modulus == 0, "total edge trace")
    return [s % modulus for s in sums]


def edge_certificate():
    h, a = 130, 2283405
    modulus = 1 << h
    rows = edge_sums(h)
    require(rows == [s % modulus for s in edge_sums(h+30)], "extra digits")
    bound = 21*a*2**95
    residues = [s*a % modulus for s in rows]
    require(bound*500 < modulus and 60*min(residues) > modulus and
            3*sum(residues) < 2*modulus, "edge certificate")
    require(min(residues) > bound and sum(residues)+bound < modulus, "strict separation")
    print("k = 94 minimum and sum", min(residues), sum(residues))


if __name__ == "__main__":
    controls()
    period()
    certificate()
    edge_certificate()
