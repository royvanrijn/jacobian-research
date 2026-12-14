"""Exact finite checks for CM_NEWTON_FIXED_DEGREE_LEVELS.md (SageMath 10.9)."""

from itertools import product

from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    PolynomialRing,
    matrix,
    prime_range,
    set_random_seed,
)

DEGREES = {2: 1, 3: 3, 4: 2, 6: 1}


def coefficients(b, s):
    if b == 2:
        return -(1 + s), s, 0
    if b == 3:
        return 9, 24 * s, 16 * s**2
    if b == 4:
        return 2, s, 0
    if b == 6:
        return 0, -3, 2 - 4 * s
    raise ValueError(b)


def cubic(b, s, X):
    A, B, C = coefficients(b, s)
    return X**3 + A * X**2 + B * X + C


def quotient(b, s, X):
    if b == 2:
        return X - 1
    if b == 3:
        return X + 48 * s / X + 64 * s**2 / X**2 + 12
    if b == 4:
        return X + 2 + s / X
    if b == 6:
        return X
    raise ValueError(b)


def check_maps():
    s = PolynomialRing(QQ, "s").fraction_field().gen()
    X = PolynomialRing(s.parent(), "X").gen()
    for b, d in DEGREES.items():
        f = cubic(b, s, X)
        R = quotient(b, s, X.parent().fraction_field().gen())
        assert max(R.numerator().degree(), R.denominator().degree()) == d
        assert R.derivative() ** 2 * f == (-d) ** 3 * cubic(b, 1 - s, R / (-d))
        A, B, _ = coefficients(b, s)
        j = 256 * (A**2 - 3 * B) ** 3 / f.discriminant()
        assert (
            max(j.numerator().degree(), j.denominator().degree())
            == {2: 6, 3: 4, 4: 3, 6: 2}[b]
        )
    print("Four quotient identities and j-degrees over Q(s)")


def hyp(x, parameters, lower=None):
    k = x.base_ring()
    p = int(k.characteristic())
    values = [k.one()]
    if lower is None:
        lower = [k.one()] * (len(parameters) - 1)
    for j in range(p - 1):
        a = values[-1]
        for z in parameters:
            a *= z + j
        if not a:
            break
        a /= j + 1
        for z in lower:
            a /= z + j
        values.append(a)
    return x.parent()(values)


def check_polynomials():
    total = 0
    for p0 in prime_range(5, 104):
        p = int(p0)
        k = GF(p)
        x = PolynomialRing(k, "x").gen()
        X = PolynomialRing(x.parent(), "X").gen()
        y = x.parent().fraction_field().gen()
        h = (p - 1) // 2
        for b in DEGREES:
            n = p // b
            a = k.one() / b
            N = int(-a)
            F = hyp(x, [a, 1 - a])
            L = F((1 - x) * k(2) ** (-1))
            assert L.degree() == n
            const = {2: k(-1) ** h, 3: k.one(), 4: k(2) ** h, 6: k(3) ** h}[b]
            assert (cubic(b, x, X) ** h)[p - 1] == const * F
            assert hyp(x, [a, 1 - a, k(2) ** (-1)])(1 - x**2) == L**2
            assert hyp(x, [a / 2, (1 - a) / 2])(1 - x**2) == x ** (p * (n % 2)) * L
            for z in [a, 1 - a]:
                assert hyp(x, [z, z]) == (1 - y) ** int(-z) * L((1 + y) / (1 - y))
            assert hyp(x, [a, k(2) ** (-1)])(1 - x**2) == y**N * L((1 + y**2) / (2 * y))
            total += 1
    print("Polynomial checks, prime/signature pairs:", total)


def check_trace():
    set_random_seed(16122026)
    counts = [0, 0]
    for p in (53, 59, 61, 67):
        k = GF(p**2, "w")
        w = k.gen()
        u = w - w**p
        assert u**p == -u and u
        x = PolynomialRing(k, "x").gen()
        X = x.parent().fraction_field().gen()
        for b, d in DEGREES.items():
            a = k.one() / b
            F = hyp(x, [a, 1 - a])
            const = {
                2: k(-1) ** ((p - 1) // 2),
                3: k.one(),
                4: k(2) ** ((p - 1) // 2),
                6: k(3) ** ((p - 1) // 2),
            }[b]
            for twist in [False, True]:
                c = k(-d).sqrt() if twist else k.one()
                e = d if twist else 1
                for j in range(2, 7):
                    v = u * j if twist else k(j)
                    s = (1 - v) / 2
                    assert s**p == (1 - s if twist else s)
                    E = EllipticCurve(
                        k, [0, coefficients(b, s)[0], 0, *coefficients(b, s)[1:]]
                    )
                    R = quotient(b, s**p, X) if twist else X
                    D = R.derivative()

                    def phi(P, p=p, R=R, E=E, c=c, D=D):
                        if not P:
                            return P
                        t = P[0] ** p
                        if R.denominator()(t) == 0:
                            return E(0)
                        return E(R(t) / c**2, P[1] ** p * D(t) / c**3)

                    trace = e * const * F(s) / c
                    assert trace**p == trace
                    t = int(ZZ(trace))
                    if t > p // 2:
                        t -= p
                    assert t * t < 4 * p * e
                    for P in E.gens():
                        Q = phi(P)
                        assert phi(Q) + p * e * P == t * Q
                    counts[int(twist)] += 1
    print("Frobenius characteristic equations on rational and exchanged lifts:", counts)


def check_pivots():
    p = 211
    z = PolynomialRing(GF(p), "z").gen()
    k = GF(p**2, "a", modulus=z**2 + 1)
    x = PolynomialRing(k, "x").gen()
    a = k.gen()
    assert a**p == -a
    for upper, beta in [([1, a], 1), ([1, a], 1 + 2 * a), ([1], 1 + a)]:
        H = hyp(x, upper, [beta])
        J = hyp(x, [k(i) ** p for i in upper], [k(beta) ** p])
        rows = [
            H**i * J**j * x**t
            for i, j, t in product(range(4), range(4), range(5))
            if i + j <= 3
        ]
        assert len(rows) == 50 and 10 * 4 + 2 * 45 < p
        # A nonzero specialized determinant proves independence over k(x^p).
        assert any(
            matrix(k, [(f % (x**p - y)).padded_list(p) for f in rows]).rank() == 50
            for y in (k.one(), a, a + 1)
        )
    print("Quadratic product ranks at p=211: 50, 50, 50")


def check_integral():
    count = 0
    for p0 in prime_range(5, 60):
        p = int(p0)
        k = GF(p)
        x = PolynomialRing(k, "x").gen()
        for m in range(2, min(p, 7)):
            for N in range(1, p):
                H = hyp(x, [m, k(-N)])
                assert H.degree() == min(p - m, N)
                if N >= m - 1:
                    R = sum(
                        ZZ(m - 1).binomial(j)
                        * ZZ(N).binomial(j)
                        * (-x) ** j
                        * (1 - x) ** (m - 1 - j)
                        for j in range(m)
                    )
                    assert H == (1 - x) ** (N - m + 1) * R and R(1) != 0
                    if N <= p - m:
                        assert R.degree() == m - 1
                count += 1
    print("Integral upper parameter checks:", count)


if __name__ == "__main__":
    check_maps()
    check_polynomials()
    check_trace()
    check_pivots()
    check_integral()
