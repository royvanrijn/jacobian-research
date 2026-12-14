"""Run with SageMath 10.9 (sage -python verify_cm_newton_riccati_ordinary.py).

Check the certificate, Gauss termination, direct quotient Cartier matrices
and twists of both cover types. No asymptotic inference uses the sample.
"""

from sage.all import GF, PolynomialRing, matrix, prime_range


def gauss(x, alpha, beta, k):
    p = int(x.base_ring().order())
    coeff = [1]
    for j in range(1, k + 1):
        coeff.append((coeff[-1] * (alpha + j - 1) * (beta + j - 1) * pow(j, -2, p)) % p)
    return x.parent()(coeff)


def check_certificate():
    p = 127189
    x = PolynomialRing(GF(p), "x").gen()
    lower = p - 2
    roots = set()
    for r, k, a, b, c, t, bound, expected in (
        (1, 9084, 701, 11, 90, 589, 3766, [2, 127188]),
        (3, 27254, 1000, 25, 63, 876, 5593, []),
        (5, 45424, 1187, 36, 53, 1046, 6682, [12964, 114226]),
    ):
        assert k == r * p // 14 and (2 * a + 2) * c + a < p
        assert 0 < t < p and 0 < c < p and a > 0 and b > 0
        assert t * (a + b + t) < (a + 1) * (b + 1) * (c + 1)
        assert max(a, 2 + (a + p * b + k * c) // t) == bound
        lower -= bound
        H = gauss(x, -k, k + 1, k)
        poly = H.gcd(x**p - x).monic()
        for z in expected:
            assert H(z) == 0
            poly, rem = poly.quo_rem(x - z)
            assert rem == 0
        assert poly == 1
        roots.update(expected)
        print(f"p={p}, r={r}, bound={bound}, roots={expected}")
    assert lower == 111146 and p - 2 - len(roots) == 127183


def check_gauss(p, x):
    for alpha in range(p):
        for beta in range(p):
            k = min(-alpha % p, -beta % p)
            H = gauss(x, alpha, beta, p - 1)
            assert H.degree() == k and H(0) == 1
            L = (
                x * (1 - x) * H.derivative(2)
                + (1 - (1 + alpha + beta) * x) * H.derivative()
                - alpha * beta * H
            )
            assert L == 0


def ordinary(f, p):
    assert f.gcd(f.derivative()).degree() == 0
    g = (f.degree() - 1) // 2
    coeff = f ** ((p - 1) // 2)
    return (
        matrix(f.base_ring(), g, g, lambda i, j: coeff[(i + 1) * p - (j + 1)]).det()
        != 0
    )


def check_curves(p, x):
    field = x.base_ring()
    ext = GF(p**2, "w")
    H = [gauss(x, -k, k + 1, k) for k in range((p + 1) // 2)]
    quotients = covers = 0
    prev, cur = x.parent()(2), x
    for m in range(2, 14):
        prev, cur = cur, x * cur - prev
        if m == 2 or m % p == 0:
            continue
        for z in range(2, p):
            predicted = all(
                H[r * p // (2 * m)](1 - z) != 0 for r in range(1 if m % 2 else 2, m, 2)
            )
            assert ordinary(cur + 2 - 4 * z, p) == predicted
            quotients += 1
        for b in (field(1), field.multiplicative_generator()):
            sq = ext(b).sqrt()
            for a in range(p):
                if a * a == 4 * b:
                    continue
                xi = (1 + ext(a) / (2 * sq)) / 2
                assert xi**p == (xi if b.is_square() else 1 - xi)
                for e in (0, 1):
                    predicted = all(
                        H[(2 * h - e) * p // (2 * m)](xi) != 0
                        for h in range(1, (m + e) // 2 + 1)
                    )
                    assert (
                        ordinary(x**e * (x ** (2 * m) + a * x**m + b), p) == predicted
                    )
                    covers += 1
    return quotients, covers


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this check.")
    check_certificate()
    counts = [0, 0, 0]
    for p0 in prime_range(3, 32):
        p = int(p0)
        x = PolynomialRing(GF(p), "x").gen()
        check_gauss(p, x)
        q, c = check_curves(p, x)
        counts[0] += p * p
        counts[1] += q
        counts[2] += c
    print("Gauss equations, Dickson quotients, twisted covers:", *counts)


if __name__ == "__main__":
    main()
