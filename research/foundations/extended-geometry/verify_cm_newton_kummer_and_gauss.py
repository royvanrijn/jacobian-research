"""Run in SageMath 10.9 using sage -python verify_cm_newton_kummer_and_gauss.py."""

from math import comb

from sage.all import GF, QQ, PolynomialRing, matrix, prime_range


def cutoff(a):
    p = int(a.parent().characteristic())
    return int(-a) if a**p == a else p - 1


def series(x, upper, lower):
    field = x.base_ring()
    parameters = [field(a) for a in (*upper, *lower)]
    n = min(map(cutoff, parameters))
    coeff = [field.one()]
    for i in range(n):
        term = coeff[-1] / field(i + 1)
        for a in parameters[: len(upper)]:
            term *= a + i
        for b in parameters[len(upper) :]:
            term /= b + i
        coeff.append(term)
    return x.parent()(coeff)


def kummer(x, alpha, beta):
    p = int(x.base_ring().characteristic())
    H = series(x, [alpha], [beta])
    n = H.degree()
    kappa = -(n + alpha) * H[n]
    e = p - 1 - n if kappa else 0
    S = x**e * H
    a, b = alpha - e, beta - 2 * e
    assert H(0) == 1 and S.degree() < p
    assert e * (e + 1 - beta) == 0
    assert (
        x**2 * S.derivative(2) + x * (b - x) * S.derivative() - a * x * S
        == kappa * x**p
    )
    if not kappa:
        assert H.gcd(H.derivative()).degree() == 0
    return S, e


def test_kummer(p):
    field = GF(p)
    x = PolynomialRing(field, "x").gen()
    total = early = 0
    for alpha in field:
        for beta in field:
            if not beta:
                continue
            _, e = kummer(x, alpha, beta)
            total += 1
            early += int(e > 0)
    K = GF(p**2, "w")
    z = PolynomialRing(K, "z").gen()
    w = K.gen()
    for alpha in [w, w + 1, -w, K(-2)]:
        for beta in [w, w + 1, w**p] + [K(i) for i in range(1, p)]:
            _, e = kummer(z, alpha, beta)
            total += 1
            early += int(e > 0)
    return total, early


def test_quotient():
    # For n=2 both inequalities governing elimination hold already at 1009.
    p = 1009
    field = GF(p)
    x = PolynomialRing(field, "x").gen()
    n = 2
    A = n * n
    L, M = (2 * A + 2) * n, 2 * n * n
    assert (6 * M + 1) * L + 2 * M < p
    for beta in (1, 3):
        S, e = kummer(x, field(1), field(beta))
        assert e == beta - 1
        V = S.derivative()
        # At beta=3 the omitted constant and linear terms contribute 2x².
        if beta == 1:
            assert x * (V - S) == x**p
        else:
            assert x * (V - S) == 2 * x**2 + 2 * x**p
        polys = [
            x ** (i + p * j) * S**u * V**v
            for i in range(A + 1)
            for j in range(n + 1)
            for u in range(n + 1)
            for v in range(n + 1 - u)
        ]
        width = max(P.degree() for P in polys) + 1
        rank = matrix(
            field, [P.list() + [0] * (width - P.degree() - 1) for P in polys]
        ).rank()
        assert rank == len(polys) - (A - max(1, e) + 1) * n * comb(n + 1, 2)
        print(f"p={p}, beta={beta}, rank={rank}/{len(polys)}")


def test_gauss(p):
    k = GF(p)
    x = PolynomialRing(k, "x").gen()
    for a in k:
        for b in k:
            H = series(x, [a, b], [1])
            A, B = sorted([cutoff(a), cutoff(b)])
            assert H.degree() == A
            assert H(x + 1).valuation() == max(0, A + B - p + 1)
            assert H.gcd(H.derivative()).degree() == max(0, A + B - p)
        T = series(x, [a, 1 - a, k(1) / 2], [1, 1])
        H = series(x, [a, 1 - a], [1])
        assert T(4 * x * (1 - x)) == H**2
        if a and a != 1:
            assert T(4 * x * (1 - x))[1] != (H(4 * x * (1 - x)) ** 2)[1]
    F = series(x, [k(3) / 2, 1], [2])
    assert len(F.roots()) == (p - 3) // 2
    J = series(x, [1, k(1) / 2], [1])
    assert (1 - x) * J.derivative() + ((p - 1) // 2) * J == 0
    for a, b in [(QQ(1) / 2, QQ(1) / 3), (-QQ(7) / 3, QQ(5) / 2)]:
        G = series(x, [k(a), k(b)], [1])
        vals = [QQ(1)]
        for t in range(1, 3 * p):
            vals.append(vals[-1] * (a + t - 1) * (b + t - 1) / t**2)
        for t, c in enumerate(vals):
            u, v = divmod(t, p)
            assert k(c) == G[v] * k(vals[p * u])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this check.")
    test_quotient()
    total = early = gauss = clausen = 0
    for q in prime_range(5, 44):
        p = int(q)
        count, e = test_kummer(p)
        total += count
        early += e
        test_gauss(p)
        gauss += p * p
        clausen += p
    print(
        "Kummer cases, positive shifts, Gauss pairs, Clausen identities:",
        total,
        early,
        gauss,
        clausen,
    )


if __name__ == "__main__":
    main()
