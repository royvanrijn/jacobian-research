"""Exact identities and finite tests for the two quotient families. Run with sage -python."""

from sage.all import (
    GF,
    QQ,
    PolynomialRing,
    QuadraticField,
    Zmod,
    lcm,
    matrix,
    prime_range,
)


def family(d):
    """Bogo–Li (34) for 17, Bouw–Möller (10)–(11) for 13, after scaling X."""
    K = QuadraticField(d, "s")
    s = K.gen()
    a = (1 + s) / 2
    P = PolynomialRing(K, "u")
    u = P.gen()
    S = PolynomialRing(P, "x")
    x = S.gen()
    if d == 17:
        A = 10 + 5 * a
        B = -10 - 6 * a
        C = 3 + a
        D = -(827 + 529 * a) / 4
        E = 816 + 544 * a
        F = -(4597 + 2943 * a) / 2
        G = 9214 + 5882 * a
        f = (x * x + (A + B) * x + A * B + (A - B) ** 2 * u) * (
            x**3 + C * x**2 + (D + E * u) * x + F + G * u
        )
    else:

        def fold(w, coeff):
            ps = [P(2), P(1)]
            for j in range(2, w + 1):
                ps.append(ps[-1] - u * ps[-2])
            return sum(c * u**i * (ps[w - 2 * i] if w > 2 * i else 1) for i, c in enumerate(coeff))

        f = x**5 + x**4 + fold(2, [-14992 + 4160 * s, 30011 - 8320 * s]) / 64 * x**3
        f += fold(3, [7488 * s - 27000, -7488 * s + 26991]) / 32 * x**2
        f += (
            fold(
                4,
                [-31629312 * s + 114041088, 124405632 * s - 448550784, -185552640 * s + 669019797],
            )
            / 4096
            * x
        )
        f += (
            fold(
                5,
                [
                    -1585778688 * s + 5717606400,
                    4758908544 * s - 17158488768,
                    11440882287 - 3173129856 * s,
                ],
            )
            / 32768
        )
    return K, u, x, f


def equations(d, s, u):
    if d == 17:
        L, M = (1151 - 217 * s) / 64, (119 + 95 * s) / 128
        c, h, v = (15 * s - 105) / 16, (5 * s - 27) / 8, (4153 - 815 * s) / 128
    else:
        L, M = 2 - 71 * s / 128, (91 - 28 * s) / 48
        c, h, v = (15 * s - 120) / 64, (3 * s - 42) / 64, (6468 - 1785 * s) / 2048
    U, V = u * (1 - 4 * u) * (1 - L * u), 1 - M * u
    return [
        (U, U.derivative(), c + 15 * U[3] * u / 16),
        (U * V, U.derivative() * V + M * U, h + v * u + 3 * (U * V)[4] * u**2 / 16),
    ]


def supported(n, bad):
    return (
        set(QQ(n).numerator().prime_divisors() + QQ(n).denominator().prime_divisors()) <= bad
        and n != 0
    )


def integral(values, bad):
    return supported(lcm([b.denominator() for z in values for b in z.list()]), bad)


def identities(d, K, u, x, f, ops):
    """Polynomial identities, denominators and invertibility at the two branch points."""
    bad = {2, 3, d} if d == 17 else {2, 3, 7, d}
    s = K.gen()
    if d == 17:
        r, t, w = 3 * s + 13, -(7 * s + 33) / 4, -(5 * s + 25) / 2
        delta, N, a, b = (1 + s) / 2, 4, 5, 3
    else:
        r, t, w = (33 - 9 * s) / 4, (5 * s - 19) / 4, 2 * s - 8
        delta, N, a, b = (1 - s) / 2, 3, 4, 4
    assert f.degree() == 5 and f.is_monic()
    assert all(2 * z.degree() <= 5 - i for i, z in enumerate(f))
    assert x.parent()([z[0] for z in f]) == (x - r) ** 2 * (x - t) ** 2 * (x - w)
    assert r / t == -(delta**2) / N and (r - w) / (t - w) == delta**2 and delta.norm() == -N
    assert integral([r, t, w, delta], bad) and supported(
        (r * t * (r - w) * (t - w) * (r - t)).norm(), bad
    )
    L = ops[0][0][3] / 4
    M = -ops[1][0][4] / ops[0][0][3]
    assert all(supported(v.norm(), bad) for v in (L, M, L - 4, M - 4, L - M))
    disc = f.discriminant()
    assert disc == disc[a] * u**a * (1 - 4 * u) ** 2 * (1 - L * u) ** b and supported(
        disc[a].norm(), bad
    )
    # Recover R by coefficient comparison over K(u), then test in K[u,x].
    F = u.parent().fraction_field()

    def du(g):
        return x.parent()([z.derivative() for z in g])

    g = du(f)
    for j, (A, B, C) in enumerate(ops, 1):
        assert A.degree() == j + 2 and A[0] == 0 and A[1] == B[0] == 1
        assert B.degree() == j + 1 and C.degree() == j and supported(A[j + 2].norm(), bad)
        lhs = x ** (j - 1) * (A * (3 * g * g - 2 * f * du(g)) - 2 * B * f * g + 4 * C * f * f)

        def exact(R):
            return 4 * R.derivative() * f - 6 * R * f.derivative()

        cols = [exact(x**i) for i in range(8)]
        mat = matrix(F, [[h[i] for h in cols] for i in range(12)])
        v = mat.solve_right(matrix(F, 12, 1, [lhs[i] for i in range(12)]))
        R = x.parent()([u.parent()(z) for z in v.list()])
        assert lhs == exact(R)
        assert integral([c for z in [*f, *R, A, B, C] for c in z], {2, 3})
    # Coefficients of (1+t)^(5-i) f_i(t/(1+t)^2) to order one at t=-1.
    ring = PolynomialRing(K, "X")
    X = ring.gen()
    g = ring(
        [z[(5 - i) // 2] * (-1) ** ((5 - i) // 2) if i % 2 else K.zero() for i, z in enumerate(f)]
    )
    gt = ring(
        [
            z[(5 - i) // 2] * (-1) ** ((5 - i) // 2) if not i % 2 else -((5 - i) // 2) * g[i]
            for i, z in enumerate(f)
        ]
    )
    assert supported(g.discriminant().norm(), bad)
    rows = []
    for j in (1, 2):
        S = (X ** (j - 1) * gt * g.derivative().inverse_mod(g)) % g
        H, rem = (-(X ** (j - 1)) * gt + S * g.derivative()).quo_rem(2 * g)
        W = H - S.derivative()
        assert not rem and W.degree() <= 3 and integral([*W, *S], bad)
        assert -(X ** (j - 1)) * gt == 2 * g * (W + S.derivative()) - S * g.derivative()
        rows.append([W[2], W[3]])
    det = matrix(K, rows).det().norm()
    assert det == (-QQ(9) / (2**29 * 17**3) if d == 17 else -QQ(2**16 * 49) / (27 * 13**3))
    assert supported(det, bad)


def cusp(op, size):
    """Normalized cusp solution, coefficients of degrees 0 through size-1."""
    A, B, C = op
    out = [A.base_ring().one()]
    for n in range(1, size):
        z = 0
        for a in range(2, min(A.degree(), n + 1) + 1):
            i = n + 1 - a
            z += (A[a] * i * (i - 1) + B[a - 1] * i + C[a - 2]) * out[i]
        out.append(-z / (n * n))
    return out


def specialize(op, s):
    ring = PolynomialRing(s.parent(), "u")

    def reduce(z):
        return s.parent()(z[0]) + s * s.parent()(z[1])

    return [ring([reduce(c) for c in h]) for h in op]


def small_example():
    K, u, _x, _f = family(17)
    op = equations(17, K.gen(), u)[1]
    A, B, C = specialize(op, GF(13)(2))
    assert A(4) and A.parent()(cusp((A, B, C), 13)) == A.parent()([1, 7, 8, 1])
    s = Zmod(169)(132)
    assert s**2 == 17
    z = local_solution(specialize(op, s), s.parent()(4), 13)
    assert z[:8] == [0, 1, 36, 111, 78, 143, 13, 39]


def exceptional():
    p = 31327
    for alpha, deg in [(30425, 7830), (903, 7831)]:
        K, u, _x, _f = family(17)
        s = GF(p)(2 * alpha - 1)
        assert s**2 == 17
        A, B, C = specialize(equations(17, K.gen(), u)[1], s)
        H = A.parent()(cusp((A, B, C), p))
        assert H.degree() == 7831 and not (A * H.derivative(2) + B * H.derivative() + C * H)
        common = H.gcd(H.derivative())
        assert H.degree() - common.degree() == deg
        if deg == 7830:
            b = 128 / (119 + 95 * s)
            assert common == A.parent().gen() - b and H.derivative(2)(b)
            assert all(GF(p)(t) / (1 + t) ** 2 == b for t in (5839, 1631))
        print(f"p={p}, alpha={alpha}, second degree {H.degree()}, radical degree {deg}")


def local_solution(op, b, p):
    """Fixed-center solution with value zero and slope one."""
    A, B, C = [h(h.parent().gen() + b) for h in op]
    z = [b.parent().zero(), b.parent().one()]
    for n in range(2, p):
        c = 0
        for a in range(1, min(n, A.degree()) + 1):
            i = n - a
            c += (A[a] * i * (i - 1) + B[a - 1] * i + (C[a - 2] if a >= 2 else 0)) * z[i]
        z.append(-c / (A[0] * n * (n - 1)))
    return z


def pade(op, e):
    """Reconstruct over the number field, including terms beyond the first block."""
    T = op[0].parent()
    if not e:
        return T.one()
    y = T(cusp(op, 2 * e + 1))
    moments = []
    for i in range(2 * e):
        moments.append(y.derivative()[i] - sum(moments[k] * y[i - k] for k in range(i)))
    mat = matrix(T.base_ring(), e, e, lambda a, b: moments[a + b])
    rhs = matrix(T.base_ring(), e, 1, [-moments[a + e] for a in range(e)])
    return T([1] + mat.solve_right(rhs).list()[::-1])


def samples(d, K, u, x, f, ops):
    tested = hits = 0
    cases = set()
    polys = {}
    for p in prime_range(5, 32):
        if p == d or (d, p) == (13, 7):
            continue
        p = int(p)
        split = GF(p)(d).is_square()
        field = GF(p) if split else GF(p**2, "a")
        m = (p - 1) // 2
        for s in field(d).sqrt(all=True):
            ring = PolynomialRing(PolynomialRing(field, "u"), "x")
            power = ring(specialize(f, s)) ** m
            for j, op in enumerate(ops, 1):
                row = j if split else 3 - j
                k = (5 * m - row * p + j) // 2
                assert not power[(3 - row) * p - j]
                A, B, C = specialize(op, s)
                H = power[row * p - j]
                H = H * H[0] ** (-1)
                assert H.degree() == k and H == A.parent()(cusp((A, B, C), p))
                assert not (A * H.derivative(2) + B * H.derivative() + C * H)
                Q = H // H.gcd(H.derivative())
                assert H.gcd(A).degree() == k - Q.degree()
                assert k - Q.degree() in ([0] if j == 1 else [0, 1])
                key = (j, Q.degree())
                if key not in polys:
                    polys[key] = pade(op, key[1])
                assert specialize([polys[key]], s)[0] == Q * Q[0] ** (-1)
                ell = int(A.degree())
                if k + 1 + ell > p:
                    continue
                for b in sorted(set([field(i) for i in range(p)] + H.roots(multiplicities=False))):
                    if not A(b):
                        continue
                    failed = not H(b)
                    z = local_solution((A, B, C), b, p)
                    for n in range(k + 1, p - ell + 1):
                        assert (not any(z[n : n + ell])) == failed
                        tested += 1
                        hits += int(failed)
                        cases.add((split, j, failed))
    assert len(cases) == 8
    print(f"D={d}: {tested} windows, {hits} vanishing, both splitting types and labels")


if __name__ == "__main__":
    for d in (13, 17):
        K, u, x, f = family(d)
        ops = equations(d, K.gen(), u)
        identities(d, K, u, x, f, ops)
        samples(d, K, u, x, f, ops)
    small_example()
    exceptional()
