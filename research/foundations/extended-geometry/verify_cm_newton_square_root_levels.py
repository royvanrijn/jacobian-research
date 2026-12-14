"""Finite proof checks for CM_NEWTON_SQUARE_ROOT_LEVELS.md with SageMath 10.9."""

from collections import Counter
from itertools import product

from sage.all import GF, ZZ, PolynomialRing, matrix


def truncation(x, m, alpha, beta):
    """alpha=None gives Kummer, otherwise Gauss. Apply the p-m cutoff."""
    k = x.base_ring()
    p = int(k.characteristic())
    values = [k.one()]
    for j in range(p - m):
        v = values[-1] * (m + j) / ((beta + j) * (j + 1))
        if alpha is not None:
            v *= alpha + j
        values.append(v)
    return x.parent()(values)


def test_equations(x, alpha, beta):
    p = int(x.base_ring().characteristic())
    H = truncation(x, 1, alpha, beta)
    u = 1 - beta
    if alpha is None:
        A, B, V = x, u + x, -u - H[p - 1] * x**p
    else:
        A, B, V = x * (1 - x), u + alpha * x, -u - (alpha - 1) * H[p - 1] * x**p
    assert H.degree() == p - 1 and V.degree() == p
    assert A * H.derivative() == B * H + V
    assert V.derivative() == 0 and V.gcd(H) == 1
    # Keep the numerator and denominator of (10) apart.
    assert A * (H / V).derivative() == B * (H / V) + 1
    J = H
    for m in range(2, min(p, 6)):
        J = J + x * J.derivative() / (m - 1)
        assert J == truncation(x, m, alpha, beta)
    return H


def test_rank(x, H, J):
    """Certify a maximal minor over k(x^p) by specializing x^p to a scalar."""
    k = x.base_ring()
    p = int(k.characteristic())
    products = [x.parent().one(), H, J, H**2, H * J, J**2]
    a = 4
    M = len(products)
    assert a * M + 2 * M * (M - 1) // 2 < p
    for y in (k.zero(), k.one(), k.gen()):
        rows = [
            ((x**j * f) % (x**p - y)).padded_list(p)
            for j in range(a + 1)
            for f in products
        ]
        if matrix(k, rows).rank() == len(rows):
            return len(rows)
    raise ArithmeticError("No full rank minor at the chosen specializations")


def test_conjugates():
    p = 211
    z = PolynomialRing(GF(p), "z").gen()
    k = GF(p**3, "a", modulus=z**3 + z + 1)
    x = PolynomialRing(k, "x").gen()
    a = next(
        v
        for v in (k.gen(), k.gen() ** 2, k.gen() ** 3)
        if matrix(
            GF(p),
            [
                k.one().polynomial().padded_list(3),
                v.polynomial().padded_list(3),
                (v**p).polynomial().padded_list(3),
            ],
        ).rank()
        == 3
    )
    ranks = []
    for alpha, beta in [(a, k.one()), (a, 2 * a + 1), (None, 1 - a)]:
        H = test_equations(x, alpha, beta)
        J = test_equations(x, None if alpha is None else alpha**p, beta**p)
        assert all(H(t) ** p == J(t) for t in range(p))
        ranks.append(test_rank(x, H, J))
    assert ranks == [30] * 3
    print("Two conjugates at p=211, ranks over k(x^p):", ranks)


def test_shortened():
    p = 7
    z = PolynomialRing(GF(p), "z").gen()
    k = GF(p**p, "w", modulus=z**p - z - 1)
    w = k.gen()
    x = PolynomialRing(k, "x").gen()
    assert w**p == w + 1
    cases = 0
    maxima = [0] * 4
    for a, b in product(range(p), repeat=2):
        if a == b == 0:
            continue
        alpha = a * w if a else None
        beta = b * w + 1
        if a == b:
            # Add a common invariant difference outside F_p in a separate test.
            continue
        test_equations(x, alpha, beta)
        for m in range(1, 5):
            H = truncation(x, m, alpha, beta)
            J = truncation(x, m, None if alpha is None else alpha + a, beta + b)
            assert all(J(t) == H(t) ** p for t in range(p))
            M = max(Counter(H(t) for t in range(p)).values())
            maxima[m - 1] = max(maxima[m - 1], M)
            assert M <= (1 if not a * b else max(3, m))
            cases += 1
        if a * b:
            # Direct expansion of the t^(-1) coefficient after the constant term.
            r = alpha / a - beta / b
            s = k.one() / a - k.one() / b
            for v in list(GF(p)):
                if v == 1:
                    continue
                direct = sum((j * r + (j * (j - 1) // 2) * s) * v**j for j in range(p))
                assert direct == r * v / (1 - v) + s * (v / (1 - v)) ** 2
    # Equal nonzero shifts occur over degree 2p, using Frobenius squared.
    k = GF(
        p ** (2 * p),
        "v",
        modulus=z**14 + 5 * z**7 + 6 * z**5 + 2 * z**4 + 3 * z**2 + 6 * z + 3,
    )
    v = k.gen()
    w = min(
        (z**p - z - 1).change_ring(k).roots(multiplicities=False),
        key=lambda a: a.polynomial().list(),
    )
    h = v ** ((p ** (2 * p) - 1) // (p**2 - 1))
    assert h**p != h and h ** (p**2) == h
    alpha, beta = w + h, w
    assert alpha ** (p * p) - alpha == beta ** (p * p) - beta == 2
    x = PolynomialRing(k, "x").gen()
    test_equations(x, alpha, beta)
    for m in range(1, 5):
        H = truncation(x, m, alpha, beta)
        assert max(Counter(H(t) for t in range(p)).values()) <= max(2, m)
    print(
        "Shortened orbits at p=7:",
        cases,
        "unequal-shift tests, maxima",
        maxima,
        "and 4 equal-shift tests",
    )


def test_sums():
    # Projecting a cyclic orbit to two coordinates with distinct orders.
    p = 1009
    k = GF(p)
    g = k.multiplicative_generator()
    S = {(g ** (j * 336), g ** (j * 252)) for j in range(12)}
    assert len(S) == 12
    sums = {(a + c, b + d) for a, b in S for c, d in S}
    assert len(sums) ** 2 >= p
    # At high additive rank use (5) with c=2. This only tests the box sizes.
    P = ZZ(10**12).next_prime()
    r = 400
    M = (r + 1) * (r + 2) // 2
    L = 3
    B = 3 * M
    a = L * B
    t = B // 4
    assert 4 * L * 3 * M**2 <= P
    assert M * a + M * (M - 1) < P
    assert t * (a + 2 + 1) + 2 * t * (t - 1) < (a + 1) * B
    print("2S size", len(sums), "and (5) at", P, "with M =", M, "and t =", t)


def test_progression():
    p = 211
    k = GF(p)
    x = PolynomialRing(k, "x").gen()
    A = [k.one()]
    for j in range(1, p):
        A.append(A[-1] / j)
    Z = x.parent()(A)
    for s in (1, 2, -1):
        H = Z(s * x)
        assert x * H.derivative() == s * x * H + k(s) ** p * x**p
    assert (Z * Z(-x) - 1) % (x**p) == 0
    assert test_rank(x, Z, Z(-x)) == 30
    print(
        "Opposite exponential scales at p=211: rank 30 despite a collision modulo x^p"
    )


if __name__ == "__main__":
    test_conjugates()
    test_shortened()
    test_sums()
    test_progression()
