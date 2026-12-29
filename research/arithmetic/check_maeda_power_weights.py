"""Recompute the Manin moment and Frobenius certificates in MAEDA_PERIOD_FIBRES.md."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from ctypes import CDLL, POINTER, c_int, c_uint32
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat as Matrix, nmod_poly as Poly

from check_even_genus_periods import manin, period, require
from check_maeda_period_orders import twist


# Exponent of 2 in the weight -> auxiliary prime -> irreducible degrees.
PATTERNS = {
    4: {
        7340033: [1],
    },
    5: {
        6684673: [2],
    },
    6: {
        2752513: [2, 3],
        5767169: [1, 4],
    },
    7: {
        7340033: [1, 1, 2, 6],
        40961: [1, 2, 3, 4],
        786433: [10],
    },
    8: {
        65537: [1, 1, 1, 2, 16],
        40961: [10, 11],
    },
    9: {
        1179649: [2, 3, 37],
        786433: [1, 10, 31],
    },
    10: {
        65537: [1, 6, 7, 71],
        1179649: [2, 2, 81],
    },
    11: {
        1179649: [2, 10, 20, 54, 84],
        6946817: [17, 19, 27, 107],
    },
    12: {
        1179649: [34, 40, 41, 43, 183],
        6946817: [1, 2, 8, 17, 19, 294],
    },
    13: {
        1179649: [1, 1, 18, 81, 581],
        2752513: [7, 13, 16, 24, 290, 332],
        5767169: [1, 13, 51, 112, 505],
    },
    14: {
        2752513: [1, 4, 7, 13, 141, 1199],
        5767169: [11, 55, 93, 173, 217, 361, 455],
        6946817: [1, 2, 3, 41, 86, 272, 960],
    },
    15: {
        1179649: [1, 2, 8, 9, 11, 20, 38, 148, 525, 809, 1159],
        2752513: [1, 2, 6, 64, 435, 603, 658, 961],
        6684673: [6, 15, 340, 846, 1523],
    },
    16: {
        1179649: [3, 8, 13, 71, 466, 558, 1273, 3069],
        2752513: [1, 2, 4, 14, 343, 769, 785, 3543],
        5767169: [3, 11, 24, 86, 144, 5193],
        786433: [1, 4, 5, 9, 23, 57, 78, 464, 541, 1668, 2611],
    },
    17: {
        6946817: [3, 14, 1714, 2084, 7107],
        7340033: [6, 246, 439, 677, 1061, 1868, 2184, 4441],
    },
}


def prime(m):
    return m >= 2 and all(m % i for i in range(2, isqrt(m)+1))


def seed(k, p):
    """Odd coefficients of D(X,Y)+D(Y,X), using ordinary series coefficients."""
    n = k-2
    fact = [1]
    for i in range(1, k):
        fact.append(fact[-1]*i % p)
    inv = [1]*k
    inv[-1] = pow(fact[-1], -1, p)
    for i in range(k-1, 0, -1):
        inv[i-1] = inv[i]*i % p
    denom = Poly(inv[1:], p)
    series = Poly([2]+inv[1:], p).mul_low(denom.inverse_series_trunc(n), n)
    f = [0]*(n//2)
    for r, sign in ((n-2, 1), (2, -1)):
        for i in range(1, r+2, 2):
            f[i//2] += sign*fact[r]*inv[i]*int(series[r+1-i])
    return [(x+y) % p for x, y in zip(f, reversed(f))]


def moments(lib, k, p):
    require(prime(p) and (p-1) % k == 0, ("transform prime", k, p))
    g = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
    root = pow(g, (p-1)//k, p)
    transform = CDLL(lib).moments
    transform.argtypes = [c_int, c_uint32, c_uint32, POINTER(c_uint32), POINTER(c_uint32)]
    transform.restype = c_int
    vector = (c_uint32*(k//2-1))(*seed(k, p))
    seq = (c_uint32*(2*(k//12)))()
    result = transform(k, p, root, vector, seq)
    require(result == 0, ("moment transform", result))
    return list(seq)


def recover(seq, p):
    """Obtain a denominator by Euclid, then verify the full-degree witness."""
    d = len(seq)//2
    series = Poly(seq, p)
    a, b = Poly([0]*(2*d)+[1], p), series
    u, v = Poly([], p), Poly([1], p)
    while b.degree() >= d:
        q, r = divmod(a, b)
        a, b = b, r
        u, v = v, u-q*v
    require(v[0] and v.degree() == d, "denominator has full degree")
    v *= pow(int(v[0]), -1, p)
    h = (v*series).truncate(2*d)
    require(h.degree() < d and v.gcd(h).degree() == 0, "reduced fraction")
    return v.reverse(d)


def irreducible(f, p):
    """Check a monic factor using compositions of the Frobenius map."""
    m = f.degree()
    if m <= 1:
        return m == 1
    x = Poly([0, 1], p)

    @lru_cache(None)
    def frobenius(i):
        if i == 1:
            return x.pow_mod(p, f)
        half = frobenius(i//2)
        r = half.compose_mod(half, f)
        return r.compose_mod(frobenius(1), f) if i % 2 else r

    good = frobenius(m) == x and all(
        f.gcd(frobenius(m//q)-x).degree() == 0
        for q in range(2, m+1) if m % q == 0 and prime(q)
    )
    frobenius.cache_clear()
    return good


def check_pattern(f, p, expected):
    require(f.gcd(f.derivative()).degree() == 0, "squarefree reduction")
    lead, factors = f.factor()
    require(lead == 1 and sorted(g.degree() for g, _ in factors) == expected,
            ("cycle lengths", p))
    product = Poly([1], p)
    for g, exponent in factors:
        require(exponent == 1 and g[g.degree()] == 1 and irreducible(g, p),
                ("irreducible", p, g.degree()))
        product *= g
    require(product == f, "factor product")


def fourier(k, p):
    """Separate control in the triangular basis of cusp forms."""
    d = k//12
    prec = 2*d+1
    sigma = [0]*prec
    for i in range(1, prec):
        for j in range(i, prec, i):
            sigma[j] += i**3
    e4 = Poly([1]+[240*x for x in sigma[1:]], p)
    jacobi = [0]*prec
    j = 0
    while j*(j+1)//2 < prec:
        jacobi[j*(j+1)//2] = (-1)**j*(2*j+1)
        j += 1
    delta = Poly(jacobi, p).pow_trunc(8, prec).left_shift(1)
    step = delta.mul_low(e4.inverse_series_trunc(prec).pow_trunc(3, prec), prec)
    h = e4.pow_trunc(k//4, prec)
    t = pow(2, k-1, p)
    source, target = [], []
    for _ in range(d):
        h = h.mul_low(step, prec)
        source.append([int(h[j]) for j in range(1, d+1)])
        target.append([(int(h[2*j]) + (t*int(h[j//2]) if j % 2 == 0 else 0)) % p
                       for j in range(1, d+1)])
    return Matrix(source, p).solve(Matrix(target, p)).charpoly()


def sums(parts):
    mask = 1
    for m in parts:
        mask |= mask << m
    return mask


def possible(parts, b):
    # The blocks visited by any one cycle are filled by whole cycles.
    d = sum(parts)
    for i, length in enumerate(parts):
        rest = parts[:i] + parts[i+1:]
        for s in range((length+b-1)//b, min(length, d//b)+1):
            if length % s == 0:
                fill = sums(m//s for m in rest if m % s == 0)
                if (fill >> (b-length//s)) & 1:
                    break
        else:
            return False
    return True


def group(d, patterns):
    mask = (1 << (d+1))-1
    for parts in patterns:
        require(sum(parts) == d and min(parts) > 0, "cycle partition")
        mask &= sums(parts)
    require(mask == 1+(1 << d), "transitivity")
    if d <= 2:
        return
    for b in range(2, d):
        if d % b == 0:
            require(any(not possible(parts, b) for parts in patterns), ("blocks", b))
    require(any((d-len(parts)) % 2 for parts in patterns), "odd permutation")
    require(any(q <= d-3 and prime(q) and sum(m % q == 0 for m in parts) == 1
                for parts in patterns for q in parts), "Jordan prime cycle")


def small_twists(k):
    """Use rational tensors, direct binomial sums and the original edge code."""
    n = k-2
    b = []
    for i in range(n):
        b.append(Fraction(1+(i == 0)) - sum(comb(i, j)*v/(i+1-j)
                                              for j, v in enumerate(b)))
    f = [Fraction(0)]*(n+1)
    for r, sign in ((n-2, 1), (2, -1)):
        for i in range(1, r+2, 2):
            f[i] += sign*comb(r+1, i)*b[r+1-i]/(r+1)
    f = [x+y for x, y in zip(f, reversed(f))]
    p = 65537

    def reduce(x):
        return x.numerator*pow(x.denominator, -1, p) % p

    require(list(map(reduce, f[1::2])) == seed(k, p), "rational seed")
    rows = []
    for _ in range(2 if k == 32 else 3):
        require(manin(f), "triangle relation")
        rows.append([reduce(twist(f, ell)) for ell in (5, 13, 29)])
        g = [sum(2**(n-i)*comb(i, j)*f[i] for i in range(j, n+1)) if j % 2 else 0
             for j in range(n+1)]
        h = [x*(2**j + 2**(n-j)) + g[j] + g[n-j] for j, x in enumerate(f)]
        require(period(f, 2) == period(h, 1), "second geometric row")
        require(period(h, 2) == period(f, 4)+2**(k-1)*period(f, 1), "fourth row")
        f = h
    if k == 32:
        minors = [(rows[0][0]*rows[1][j]-rows[1][0]*rows[0][j]) % p for j in (1, 2)]
        require(minors == [25655, 25818], "two nonconstant ratios")
    else:
        require(int(Matrix(rows, p).det()) == 34409, "independent twist rows")


def controls():
    for k in (32, 64):
        small_twists(k)
    x = Poly([0, 1], 17)
    require(not irreducible(x*(x+1), 17), "reject split quadratic")
    require(possible([2, 2, 2], 2) and possible([6], 2), "allow genuine blocks")
    for test, args in (
        (recover, ([1, 1, 1, 1], 17)),
        (check_pattern, (x*x, 17, [1, 1])),
        (check_pattern, (x*(x+1), 17, [2])),
        (group, (5, [[1, 4], [1, 2, 2]])),
        (group, (6, [[6], [1, 1, 1, 1, 2]])),
        (group, (5, [[5], [1, 1, 3]])),
        (group, (5, [[5], [1, 4]])),
    ):
        try:
            test(*args)
        except ArithmeticError:
            continue
        raise ArithmeticError(("accepted bad witness", test.__name__, args))


def profile(k):
    """Compute N and the guaranteed independent degree in the M3 equality case."""
    limit = 2*(k//12)-1

    def spread(i):
        return sum(((i >> j) & 1) << (2*j) for j in range(i.bit_length()))

    r = 0
    while all(1+2*spread(i)+4*spread(r-i) <= limit for i in range(r+1)):
        r += 1
    height = max(sum(((m >> j) & 1) << ((j-1)//2) for j in range(1, m.bit_length()))
                 for m in range(1, limit+1, 2))
    return height+1, r-1


def check_prime(job):
    lib, k, p, parts = job
    f = recover(moments(lib, k, p), p)
    if k <= 2048:
        require(f == fourier(k, p), ("Fourier comparison", k, p))
    check_pattern(f, p, parts)
    return (k, p)


def main():
    controls()
    require(set(PATTERNS) == set(range(4, 18)), "exponent range")
    with TemporaryDirectory() as work:
        lib = str(Path(work)/"transform.so")
        source = Path(__file__).with_name("maeda_period_transform.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-shared",
                        "-fPIC", str(source), "-o", lib], check=True)
        jobs = [(lib, 1 << a, p, parts) for a, rows in PATTERNS.items()
                for p, parts in rows.items()]
        with ProcessPoolExecutor(max_workers=4) as pool:
            checked = set(pool.map(check_prime, reversed(jobs)))
    require(checked == {(k, p) for _, k, p, _ in jobs}, "missing prime")
    for a, rows in PATTERNS.items():
        k = 1 << a
        d = k//12
        group(d, rows.values())
        n, r = profile(k)
        if k >= 128:
            require(r >= 2, "independence of linear ratios")
        print(f"k={k:6}  S_{d:<5}  N={n:3}  signed degree={r:3}  ratio degree={r//2:2}")
    require(profile(131072) == (191, 126), "last profile")
    print(f"Checked {len(jobs)} squarefree patterns and {len(PATTERNS)} weights.")


if __name__ == "__main__":
    main()
