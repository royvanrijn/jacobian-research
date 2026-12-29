"""Finite tests in QUADRATIC_RANK_STEPS.md. Run from the root with sage -python."""

from sage.all import GF, ZZ, PolynomialRing, PowerSeriesRing, matrix

x = PolynomialRing(ZZ, "x").gen()
SEED = x**6 + 1
LONG = -2*(3*x**2 + 1)*(5*x**2 + 3)*(4*x**2 - x + 1)*(4*x**2 + x + 1)
E0 = x**3 + 1
EL = x*(x - 120)*(x + 8)


def trace(cubic, p):
    f = cubic.change_ring(GF(p))
    assert f.degree() == 3 and f.discriminant()
    return -sum(0 if not y else 1 if y.is_square() else -1 for y in map(f, GF(p)))


def quadratics(t, p):
    # Monic representatives in the affine chart. A linear form has a root at infinity.
    for c in range(p):
        yield t + c
    for b in range(p):
        for c in range(p):
            if (b*b - 4*c) % p:
                yield t*t + b*t + c


def frobenius_factor(power, genus, p):
    return matrix(GF(p), genus, genus,
                  lambda i, j: power[(i+1)*p - (j+1)]).charpoly()


def sieve(form, cubic, p, expected_trace, expected):
    f = form.change_ring(GF(p))
    t = f.parent().gen()
    g = form.degree()//2 - 1
    assert f.degree() == 2*g + 2 and f.discriminant() and not f.roots()
    a = trace(cubic, p)
    assert a == expected_trace and a % p
    m = (p-1)//2
    old = f**m
    z = frobenius_factor(old, g, p).parent().gen()
    assert frobenius_factor(old, g, p) == (z-a)**g
    counts = [0]*(g+2)
    shared = 0
    for q in quadratics(t, p):
        common = f.gcd(q)
        if common.degree():
            assert common.degree() == 2
            shared += 1
            continue
        poly = frobenius_factor(old*q**m, g+1, p)
        r = max(i for i in range(g+2)
                if any(poly % (z + sign*a)**i == 0 for sign in (-1, 1)))
        counts[r] += 1
    assert shared == g+1 and sum(counts) + shared == p*p
    assert counts == expected + [0, 0]
    print(p, "trace", a, "shared", shared, "multiplicities", counts)


def distinct_pair_test(form, cubic, p, leading):
    f = form.change_ring(GF(p))
    t = f.parent().gen()
    assert f == leading*t**(p+1) + 1 and trace(cubic, p) == 0
    m = (p-1)//2
    assert sum(bool(frobenius_factor((f*q)**m, m+1, p)[0])
               for q in quadratics(t, p)) == p*p
    print(p, "invertible for all", p*p, "distinct pairs")


def killed(form, p, n):
    # Includes infinity, with the original binary degree used for reversal.
    f = form.change_ring(GF(p))
    t = f.parent().gen()
    g = form.degree()//2 - 1
    assert n >= g+1 and f.degree() == form.degree()
    series = PowerSeriesRing(GF(p), "w", default_prec=2*n)
    hits = []
    for c in [*range(p), None]:
        h = f.reverse(2*g+2) if c is None else f(t+c)
        assert h[0]
        y = series(h/h[0]).add_bigoh(2*n).sqrt()
        assert y.prec() >= 2*n and y[0]**2 == 1 and y**2 == series(h/h[0])
        mat = matrix(GF(p), [[y[i-j] for j in range(n-g)] for i in range(n+1, 2*n)])
        if mat.rank() < n-g:
            hits.append(c)
    print(p, "killed by", n, "(None is infinity)", hits)
    return hits


def bounded(form, cubic, collision_prime, primes, bound):
    """Sieve primitive triples up to sign and reflection, allowing repeats."""
    from functools import lru_cache
    from math import gcd

    @lru_cache(None)
    def data(p):
        f = form.change_ring(GF(p))
        assert f.degree() == form.degree() and f.discriminant()
        return f, trace(cubic, p)

    @lru_cache(None)
    def passes(p, a, b, c):
        f, e = data(p)
        t = f.parent().gen()
        q = a*t*t + b*t + c
        d = q.gcd(f)
        h = f*q//(d*d)
        poly = frobenius_factor(h**((p-1)//2), form.degree()//2 - d.degree(), p)
        return not poly(e) or not poly(-e)

    def possible(p, a, b, c):
        if (b*b - 4*a*c) % p == 0:
            return True
        k = pow(a % p or b % p, -1, p)
        return passes(p, a*k % p, b*k % p, c*k % p)

    hits = []
    total = 0
    p0 = collision_prime
    for a in range(bound+1):
        for b in range(bound+1):
            if a % p0:
                residue = pow(4*a, -1, p0)*b*b % p0
                cs = range(-bound + (bound+residue) % p0, bound+1, p0)
            elif b % p0:
                continue
            else:
                cs = range(-bound, bound+1)
            for c in cs:
                if gcd(a, b, c) != 1 or b*b == 4*a*c:
                    continue
                total += 1
                if all(possible(p, a, b, c) for p in primes):
                    hits.append((a, b, c))
    print("collision prime", p0, "tested", total, "survivors", hits)
    return hits


def gains():
    from sage.all import divisors, kronecker, prime_range

    assert not bounded(SEED, E0, 5, [19, 31, 37, 43, 61, 67, 73], 128)
    primes = [37, 41, 43, 11, 47, 29, 53] + list(map(int, prime_range(59, 132)))
    hits = bounded(LONG, EL, 7, primes, 128)
    assert hits == [(16, 0, 7), (79, 10, 23)]
    u = (x-1)/(3*x+1)
    assert LONG(u)*(3*x+1)**8 == 256*LONG
    assert (16*u**2+7)*(3*x+1)**2 == 79*x**2+10*x+23
    f = LONG*(16*x**2+7)
    support = 2*3*5*7*13
    assert set(f.discriminant().prime_divisors()) == set(ZZ(support).prime_divisors())
    assert set(EL.discriminant().prime_divisors()) <= set(ZZ(support).prime_divisors())
    choices = [sign*d for sign in (-1, 1) for d in divisors(support)]
    for p in map(int, prime_range(17, 90)):
        poly = frobenius_factor(f.change_ring(GF(p))**((p-1)//2), 4, p)
        a = trace(EL, p)
        choices = [d for d in choices if not poly(kronecker(d, p)*a)]
    assert choices == [-1]
    z = (1+5*x**2)/(1+x**2)
    H = (z**2-1)*(z**2-25)*(5*z**2+3)
    B = -(z-1)*(z-5)
    A = -(z-1)*(9*z+19)
    r = -80*(z+3)**2/((z+1)*(z-5))
    s = -160*(z+3)/((z+1)**2*(z-5)**2)
    assert H == LONG*(16*x/(1+x**2)**3)**2
    assert B == (4*x/(1+x**2))**2 and A == -B*(16*x**2+7)
    assert EL(r) == H*A*(s/(z-1))**2
    print("Long multiplier", choices, "and reflected section verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    distinct_pair_test(SEED, E0, 5, 1)
    distinct_pair_test(LONG, EL, 7, 3)
    sieve(LONG, EL, 11, -4, [39, 60, 18])
    sieve(LONG, EL, 71, 8, [4845, 186, 6])
    sieve(SEED, E0, 19, 8, [328, 30])
    sieve(SEED, E0, 127, 20, [15766, 360])
    assert killed(LONG, 71, 16) == []
    assert killed(SEED, 19, 12) == [0, None]
    assert killed(SEED, 19, 3) == [0, None]
    assert killed(SEED, 19, 4) == []
    gains()
