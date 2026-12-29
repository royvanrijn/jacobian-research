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


def quartic_controls():
    # Degree-two image of the auxiliary quartic. Check the torsion control
    # and counts used in the written two-isogeny descent.
    for lam in [1, -1, 3, -3]:
        cubic = x*(x*x - lam*x + lam**2)
        assert trace(cubic, 7) == 0
    F = x**4 - x*x + 1
    assert (x*x + 1)*F == SEED
    assert F.change_ring(GF(5)).discriminant()
    assert all(F(c) % 5 and c*(c*c - 1)*(c*c + 1) % 5 == 0 for c in range(5))
    print("quartic images have order 8 at 7, all six centres at 5 covered")


def anti_reciprocal():
    p = 67
    f = SEED.change_ring(GF(p))
    t = f.parent().gen()
    a = trace(E0, p)
    assert a == -16 and f.discriminant()
    pairs = [t*t + b*t - 1 for b in range(p)] + [t]
    for q in pairs:
        assert q.discriminant() and not f.gcd(q).degree()
        pol = frobenius_factor((f*q)**33, 3, p)
        assert pol(a) and pol(-a)
    # The unextended sextic does have both copies at this prime.
    old = frobenius_factor(f**33, 2, p)
    assert old == (old.parent().gen()-a)**2
    print("anti-reciprocal pairs at 67 excluded", len(pairs))


def unit_parameters(d):
    from sage.all import QQ, QuadraticField

    u = QuadraticField(d, "u").gen()
    if d == -3:
        roots = [((1+u)/2)**j for j in range(1, 6)]
        assert len(set(roots)) == 5 and all(z != 1 and z**6 == 1 for z in roots)
    else:
        assert d == 3
        e = 2+u
        assert e.norm() == 1 and (1-e**12).norm() == -7300800
        assert all(QQ(v/12).is_integer() for v in (1-e**12).list())
        assert 7300800 == 2**6 * 3**3 * 65**2 and 3**12-2 > 1728*12**2
        roots = [s*e**n for s in (-1, 1) for n in range(-11, 12) if s < 0 or n]
    Y = {QQ(u*(z+1)/(z-1)) for z in roots if set((1-z).norm().support()) <= {2, 3}}
    positive = [1, 3] if d == -3 else [1, QQ(3)/2, QQ(5)/3, QQ(7)/4, 2, 3]
    assert Y == {0, *positive, *(-v for v in positive)}
    hits = set()
    for r in ([0, -1] if d == -3 else [0, -2]):
        for y in Y:
            if d == -3:
                v = (y+1)/2 if r == 0 else (y+3)/6
            else:
                v = y/3 if r == 0 else y-r
            if not v:
                continue  # would give infinity, excluded in both rows
            a = r+1/v
            if d == -3:
                if a.denominator() % 5 == 0:
                    hits.add(a)
            elif a != 2 and (a-2).numerator() % 5 == 0:
                hits.add(a)
    print("radicand", d, "unit parameters after collision", sorted(hits))
    return hits


def long_pencils():
    """Point the optimal map at the pair 3t^2+1. Enumerate degrees 3 to 5."""
    from collections import Counter
    from itertools import combinations_with_replacement, product
    from sage.all import QQ, QuadraticField, prod, vector
    from verify_long_twist_obstructions import CUBICS, D, R, sf, x as t
    from verify_long_two_branches import projective, restrictions

    K = QuadraticField(-15, 'w')
    w = K.gen()
    A = 3*t*t + 1
    fixed = [w/5, (1+w)/8, (-1+w)/8]
    assert D == LONG(t)
    assert D.monic() == A.monic()*prod(t*t-a.trace()*t+a.norm() for a in fixed)

    def systems(j, n):
        labels = [None, *CUBICS[j].change_ring(K).roots(multiplicities=False)]
        assert len(labels) == 4
        conj = [0]+[labels.index(a.conjugate()) for a in labels[1:]]
        for at in product(range(4), repeat=3):
            old = [0, 0, *at, *(conj[i] for i in at)]
            for i, k in combinations_with_replacement(range(4), 2):
                if sorted([conj[i], conj[k]]) != [i, k]:
                    continue
                totals = [(old+[i, k]).count(h) for h in range(4)]
                if totals.count(0) >= 2 or any(c > n or (c-n) % 2 for c in totals):
                    continue
                yield labels, at, [(i, k).count(h) for h in range(4)]

    def constraints(labels, at, add, n):
        # The line map is P / (A U) in ascending coefficient order.
        rows = []
        for a, i in zip(fixed, at):
            f = [a**j for j in range(n+1)]
            u = [A(a)*a**j for j in range(n-1)]
            row = [K.zero()]*(n+1)+u if not i else f+[-labels[i]*v for v in u]
            rows.extend([[c[k] for c in row] for k in (0, 1)])
        V = matrix(QQ, rows).right_kernel().basis_matrix()
        if not V.nrows():
            return V, None
        T = PolynomialRing(QQ, V.nrows(), 'z')
        L = PolynomialRing(K, V.nrows(), 'z')
        X = PolynomialRing(L, 'X').gen()
        Z = vector(L, L.gens())*V.change_ring(L)
        P = X.parent()(list(Z[:n+1]))
        U = X.parent()(list(Z[n+1:]))
        fibres = [U]+[P-a*(3*X**2+1)*U for a in labels[1:]]
        old = [2, 0, 0, 0]
        for i, a in zip(at, fixed):
            other = labels.index(labels[i].conjugate()) if i else 0
            for j, b in [(i, a), (other, a.conjugate())]:
                fibres[j], rem = fibres[j].quo_rem(X-b)
                assert not rem
                old[j] += 1
        eq, fresh = [], []
        for H, k, b in zip(fibres, old, add):
            r = n-k
            assert H.degree() <= r and r >= b and (r-b) % 2 == 0
            if r == 5:
                assert b == 1
                continue  # relax this condition, then refactor every candidate
            for g in restrictions(H, r, b):
                for j in (0, 1):
                    f = T({m:c[j] for m, c in g.dict().items()})
                    if f:
                        eq.append(f/f.lc())
            if r == b == 2:
                for j in (0, 1):
                    g = H[1]**2-4*H[0]*H[2]
                    fresh.append(T({m:c[j] for m, c in g.dict().items()}))
        I = T.ideal(eq)
        if I.dimension() == 2:
            assert n == 4 and len(fresh) == 2 and all(g in I for g in fresh)
            assert any(fresh)
        else:
            assert I.dimension() in (0, 1)
        return V, I

    expected = {(3, 6):(8, 8, 0, 0, 0), (4, 0):(150, 0, 0, 18, 3),
                (4, 1):(150, 0, 0, 9, 0), (4, 2):(150, 0, 0, 0, 0),
                (4, 6):(62, 0, 6, 0, 0), (5, 6):(26, 0, 0, 0, 0)}
    hits = []
    for n, j in product((3, 4, 5), (0, 1, 2, 6)):
        counts = Counter()
        for args in systems(j, n):
            counts['systems'] += 1
            V, I = constraints(*args, n)
            if I is None:
                counts['empty'] += 1
                continue
            if I.dimension() == 2:
                counts['repeated'] += 1
                continue
            for z in projective(I):
                counts['rational'] += 1
                r = z*V
                P, Q = R(list(r[:n+1])), A*R(list(r[n+1:]))
                if max(P.degree(), Q.degree()) != n or P.gcd(Q).degree():
                    continue
                h = P*Q*(P**2+CUBICS[j][2]*P*Q+CUBICS[j][1]*Q**2)
                odd = prod([a for a, e in h.factor() if e % 2], R.one())
                q, rem = odd.quo_rem(D.monic())
                if rem or q.degree() not in (1, 2):
                    continue
                d = sf(h.leading_coefficient()/D.leading_coefficient())
                assert (h/(d*D*q)).is_square()
                hits.append(d*q)
                counts['hits'] += 1
        row = tuple(counts[k] for k in ('systems', 'empty', 'repeated', 'rational', 'hits'))
        assert row == expected.get((n, j), (0,)*5)
        if row[0]:
            print("Long degree", n, "target", j, row)
    assert set(hits) == {-t*t-QQ(7)/16, -79*t*t-10*t-23, -79*t*t+10*t-23}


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
    quartic_controls()
    anti_reciprocal()
    assert not unit_parameters(-3)
    from sage.all import QQ
    assert unit_parameters(3) == {-3, -QQ(7)/4}
    long_pencils()
