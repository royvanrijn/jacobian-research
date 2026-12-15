"""Exact finite checks for CM_NEWTON_SHIFTED_LEVELS.md in SageMath 10.9."""

from itertools import product

from sage.all import GF, ZZ, PolynomialRing, matrix


def series(x, alpha, beta):
    k = x.base_ring()
    p = int(k.characteristic())
    values = [k.one()]
    for j in range(p - 1):
        upper = k.one() if alpha is None else alpha + j
        values.append(values[-1] * upper / (beta + j))
    return x.parent()(values)


def quadratic(p, d):
    z = PolynomialRing(GF(p), "z").gen()
    return GF(p**2, "w", modulus=z**2 - d)


def check_repetitions():
    for p, d in [(13, 2), (41, 3)]:
        k = quadratic(p, d)
        w = k.gen()
        x = PolynomialRing(k, "x").gen()
        if p == 13:
            H = series(x, 7 + w, k.one())
            assert [a for a in range(p) if H(1 - a) == 1] == [1, 5, 8]
            assert 5 * 8 % p == 1
        else:
            H = series(x, None, 5 + 9 * w)
            assert [a for a in range(p) if H(a) == 26 + 23 * w] == [2, 20, 32]
            assert 32**2 % p == 2 * 20 % p
    print("Both repeated ratios verified")


def transform(H, N, L, u, alpha):
    p = int(H.base_ring().characteristic())
    det = N[1] * L[0] - L[1] * N[0]
    assert det
    q = N.parent().fraction_field()
    phi = q(N) / L
    last = H[p - 1]
    if alpha is None:
        coeff = 1 + u / phi
        forcing = -u - last * phi**p
        denom = phi
    else:
        coeff = (u + alpha * phi) / (phi * (1 - phi))
        forcing = -u - (alpha - 1) * last * phi**p
        denom = phi * (1 - phi)
    T = H[0] * L**p
    for j in range(1, p):
        T += H[j] * N**j * L ** (p - j)
    Q = coeff * phi.derivative()
    V = L**p * forcing * phi.derivative() / denom
    assert T.degree() <= p
    assert T.derivative() == Q * T + V
    # Rational particular solution, up to a nonzero factor in k(y).
    R = q(T) / (L**p * forcing)
    assert R.derivative() == Q * R + phi.derivative() / denom
    assert max(R.numerator().degree(), R.denominator().degree()) == p
    return T, Q, R


def rank_test(x, group):
    p = int(x.base_ring().characteristic())
    k = x.base_ring()
    products = (
        [x.parent().one()]
        + group
        + [A * B for i, A in enumerate(group) for B in group[i:]]
    )
    rows = [x**j * P for j in range(3) for P in products]
    for v in (k.one(), k.gen(), k.gen() + 1):
        D = x**p - v
        if matrix(k, [(f % D).padded_list(p) for f in rows]).rank() == len(rows):
            return len(rows)
    raise ArithmeticError("No sampled minor certifies the product rank")


def check_transforms():
    p = 211
    k = quadratic(p, -1)
    w = k.gen()
    x = PolynomialRing(k, "x").gen()
    one = x.parent().one()
    maps = [(x, one), (x + 1, x + 2), (one, x)]
    same = [(j * (x - 1) + 1, one) for j in [1, 2, 3]]
    ranks = []
    for alpha, beta, forms in [
        (w, k.one(), same),
        (w, 2 * w + 1, maps),
        (None, 1 + w, maps),
    ]:
        H = series(x, alpha, beta)
        records = [transform(H, N, L, 1 - beta, alpha) for N, L in forms]
        if beta == 1:
            assert len({Q for _, Q, _ in records}) == 1
            denoms = [R.denominator() for _, _, R in records]
            for i, A in enumerate(denoms):
                assert A.degree() == p and all(A.gcd(B).is_one() for B in denoms[:i])
        ranks.append(rank_test(x, [T for T, _, _ in records]))
    log = x.parent()([0] + [k(j) ** (-1) for j in range(1, p)])
    group = [log(j * x) for j in (1, 2, 3)]
    for j, T in enumerate(group, 1):
        assert T.derivative() == -((j * x) ** p) / x + ((j * x) ** p - 1) / (
            x - 1 / k(j)
        )
    ranks.append(rank_test(x, group))
    assert ranks == [30] * 4
    print("Input powers through 2, ranks over k(x^p):", ranks)


def check_costs():
    # Compute column supports directly from all higher monomials.
    for r in range(1, 6):
        for c in range(1, 5):
            B = sorted(
                [m for m in product(range(c + 1), repeat=r) if sum(m) <= c],
                key=lambda m: (sum(m), m),
            )
            for M in sorted({len(B), len(B) // 2, 1}):
                edges = 0
                S = set(B[:M])
                for a in S:
                    active = {
                        i
                        for i in range(r)
                        if any(b[i] and all(x <= y for x, y in zip(a, b)) for b in S)
                    }
                    via_neighbors = {
                        i
                        for i in range(r)
                        if a[i] or tuple(t + int(j == i) for j, t in enumerate(a)) in S
                    }
                    assert active == via_neighbors
                    edges += len(active)
                assert edges <= 2 * c * M
    p = ZZ(10**14).next_prime()
    r, c, d, h = 1000, 2, 3, 1
    M = ZZ(r + c).binomial(c)
    L = 1 + h + d
    B = (c + 1) * M
    a = L * (c + 1) * B
    t = B // 4
    assert 8 * L * B**2 <= p
    assert M * (a + d * c * t + d * M) + 2 * d * c * M**2 < p
    assert t * (a + d * c * t + c + 2 * d * t + h * c * M + 1) < (a + 1) * B
    # Charging all r denominators to every row would exceed p.
    assert r * M * (M - 1) // 2 > p
    print("Local column supports and dimension inequalities:", p, M, t)


def check_heilbronn():
    cases = 0
    for p in (5, 7, 11, 13):
        mod = p * p
        teich = [pow(i, p, mod) for i in range(p)]
        cosets = [{(1 + p * j) * x % mod for x in teich[1:]} for j in range(p)]
        logs = [
            sum(pow(x, j, p) * pow(j, -1, p) for j in range(1, p)) % p for x in range(p)
        ]
        for t, h0, hi, delta in product(range(1, p), range(p), range(p), range(p)):
            shift = teich[t] + p * delta
            left = {x for x in cosets[h0] if (x - shift) % mod in cosets[hi]}
            right = {
                (1 + p * h0) * teich[u] % mod
                for u in range(1, p)
                if u != t
                and (t * logs[u * pow(t, -1, p) % p] - (h0 - hi) * u - hi * t + delta)
                % p
                == 0
            }
            assert left == right
            cases += 1
    print("Heilbronn coset pairs and shifts:", cases)


if __name__ == "__main__":
    check_repetitions()
    check_transforms()
    check_costs()
    check_heilbronn()
