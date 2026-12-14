"""Exact inputs and finite checks for the quarter-degree density proof. Run with sage -python."""

from sage.all import GF, QQ, ZZ, PolynomialRing, prime_range
from verify_cm_newton_pade_termination import equations, family, specialize, supported


def cusp_constants(d, K, f, ops):
    """Check all three cusp residues, over K before reduction."""
    bad = {2, 3, 7, 13} if d == 13 else {2, 3, 17}
    U = ops[0][0]
    V = ops[1][0] // U
    zero = {}

    def tau(t):
        return t.galois_conjugate()

    for a in [K(0), K(1) / 4, 4 / U[3]]:
        g = PolynomialRing(K, "x")([z(a) for z in f])
        r, s = [z for z, m in g.roots() if m == 2]
        (w,) = [z for z, m in g.roots() if m == 1]
        assert supported((r * s * (r - s) * (r - w) * (s - w)).norm(), bad)
        for j in (1, 2):
            for split in (True, False):
                sig = (lambda z: z) if split else tau
                i = j if split else 3 - j

                def square(r, s, j=j, i=i, sig=sig, w=w):
                    return (
                        (r ** (j - 1) / sig(r) ** (i - 1) * sig(r - s) / (r - s)) ** 2
                        * sig(r - w)
                        / (r - w)
                    )

                h = square(r, s)
                assert h == square(s, r)
                if not a:
                    zero[i, j] = h
                c = V(a) ** (j - 1) * zero[i, j] / (U.derivative()(a) * h)
                assert c == sig(V(a) ** (i - 1) / U.derivative()(a))
    assert (K(4) - 1 / m_from(ops)) != 0 and U(4)
    for z in [U.derivative()(K(1) / 4), V(K(1) / 4), V(4)]:
        assert all(z.valuation(P) == 0 for P in K.primes_above(5))


def m_from(ops):
    return -ops[1][0][4] / ops[0][0][3]


def traces(d, f):
    """Check the whole reduced progression, then count over F_p and F_(p^2)."""
    rows = {13: [(17, 9, 3, 33), (29, 10, -5, 61)], 17: [(19, 6, -6, 30), (43, 19, -5, 88)]}
    step = {13: 493, 17: 817}[d]
    assert step == rows[d][0][0] * rows[d][1][0] and 402781 % step == 0
    u = f.base_ring().gen()
    shifted = [z(4 + step * u) for z in f]
    for index, (p, s, a, c) in enumerate(rows[d]):
        assert GF(p)(s) ** 2 == d
        g = PolynomialRing(GF(p), "x")([z(4) for z in specialize(f, GF(p)(s))])
        assert g.degree() == 5 and g.is_monic() and g.is_squarefree()
        # Equality in F_p[u][x] includes every specialization of the new parameter.
        reduced = specialize(shifted, GF(p)(s))
        assert all(z == g[i] for i, z in enumerate(reduced))

        def trace(field, g=g):
            G = g.change_ring(field)
            return -sum(0 if not y else 1 if y.is_square() else -1 for y in (G(t) for t in field))

        assert trace(GF(p)) == a and trace(GF(p**2, "w")) == a * a - 2 * c
        X = PolynomialRing(QQ, "X").gen()
        F = X**4 - a * X**3 + c * X**2 - a * p * X + p**2
        assert F.is_irreducible() and c % p
        N = (c + 2 * p) ** 2 - 4 * p * a * a
        square_factor = (a * a - 4 * (c - 2 * p)) / QQ(d)
        assert square_factor > 0 and square_factor.is_square()
        assert not ZZ(N).is_square() and not (QQ(N) / d).is_square()
        mod = F.change_ring(GF(5))
        degrees = sorted(h.degree() for h, m in mod.factor())
        assert mod.is_squarefree() and degrees == ([4] if index == 0 else [2, 2])
        print(f"D={d} p={p} sigma={s}: a={a} c={c} N={N} degrees={degrees}")


def taylor(op, b, n):
    """Taylor coefficients of Z, scaled only after the recurrence."""
    A, B, C = [h(b + h.parent().gen()) for h in op]
    z = [b.parent().zero(), b.parent().one()]
    for m in range(2, n + 1):
        v = 0
        for a in range(1, min(m, A.degree()) + 1):
            i = m - a
            v += (A[a] * i * (i - 1) + B[a - 1] * i + (C[a - 2] if a >= 2 else 0)) * z[i]
        z.append(-v / (A[0] * m * (m - 1)))
    return z


def check_poles(d, K, f, ops):
    count = 0
    cases = set()
    for j, op in enumerate(ops, 1):
        z = taylor(op, K(4), 125)
        for P in K.primes_above(5):
            for r in (1, 2, 3):
                n = 5**r
                assert z[n].valuation(P) == 1 - n - r
        for p in prime_range(5, 42):
            if p == d or (d, p) == (13, 7):
                continue
            p = int(p)
            split = GF(p)(d).is_square()
            field = GF(p) if split else GF(p**2, "w")
            for s in field(d).sqrt(all=True):
                U = specialize([ops[0][0]], s)[0]
                V = specialize([ops[1][0] // ops[0][0]], s)[0]
                if not U(4) * V(4):
                    continue
                i = j if split else 3 - j
                g = PolynomialRing(U.parent(), "x")(specialize(f, s))
                H = (g ** ((p - 1) // 2))[i * p - j]
                H = H * H[0] ** (-1)
                k = H.degree()
                # Reduce at the actual prime ideal, including simultaneous cancellation in K.
                P = next(
                    P for P in K.primes_above(p) if not split or (K.gen() - int(s)).valuation(P) > 0
                )

                def red(c, P=P, field=field, split=split, p=p, s=s):
                    assert c.valuation(P) >= 0
                    if not c:
                        return field(0)
                    if split:
                        a = QQ(c[0])
                        b = QQ(c[1])
                        exp = max(0, -a.valuation(p), -b.valuation(p))
                        den = ZZ(p) ** int(exp)
                        ring = ZZ.quo(p * den)
                        lift = ring(int(s))
                        for _ in range(int(exp)):
                            lift -= (lift**2 - d) / (2 * lift)
                        val = ring(den * a) + lift * ring(den * b)
                        return field(int(val.lift()) // den)
                    return field(c[0]) + s * field(c[1])

                predicted = H(4) ** 2 * U(4) / V(4) ** (j - 1) * (V(4) ** (i - 1) / U(4)) ** p
                assert red(p * z[p]) == predicted, (j, p, s, red(p * z[p]), predicted)
                for n in range(p, min(126, p * p // 2 + 1)):
                    if n % p > k:
                        assert z[n].valuation(P) >= 0
                    else:
                        assert (p * z[n]).valuation(P) >= 0
                cases.add((split, j))
                count += 1
    assert len(cases) == 4
    print(f"D={d}: {count} local checks at u=4")


if __name__ == "__main__":
    for d in (13, 17):
        K, u, x, f = family(d)
        ops = equations(d, K.gen(), u)
        cusp_constants(d, K, f, ops)
        traces(d, f)
        check_poles(d, K, f, ops)
