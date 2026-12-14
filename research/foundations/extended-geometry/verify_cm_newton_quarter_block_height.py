"""Exact local data and finite tests for both fixed Taylor blocks. Run under SageMath."""

from sage.all import AA, GF, QQ, ZZ, HyperellipticCurve, PolynomialRing, prime_range
from verify_cm_newton_pade_termination import cusp, equations, family, specialize
from verify_cm_newton_quarter_density import taylor


def local_data(d, K, u, x, f, ops):
    U = ops[0][0]
    V = ops[1][0] // U
    L = U[3] / 4
    prime = {13: 5119, 17: 15241}[d]
    assert ZZ(prime).is_prime()
    assert (1 - 4 * L).norm() == (-QQ(3 * prime) / 1024 if d == 13 else QQ(prime) / 8)
    near = []
    for p in [5, prime] if d == 13 else [3, 5, prime]:
        a = 1 / L if p == prime else K(1) / 4
        primes = [P for P in K.primes_above(p) if (4 - a).valuation(P) > 0]
        assert sum(P.residue_class_degree() for P in primes) == (1 if p == prime else 2)
        poly = PolynomialRing(K, "x")([z(a) for z in f])
        r, s = [v for v, m in poly.roots() if m == 2]
        (w,) = [v for v, m in poly.roots() if m == 1]
        for P in primes:
            assert (4 - a).valuation(P) == 1 and U(4).valuation(P) == 1
            assert all(
                c.valuation(P) == 0
                for c in [r, s, r - s, r - w, s - w, U.derivative()(a), V(a), V(4)]
            )
            assert all(c.valuation(P) >= 0 for h in [*f, U, V, *ops[0], *ops[1]] for c in h)
            near.append((p, P))
    f0 = PolynomialRing(K, "x")([z[0] for z in f])
    r, s = [v for v, m in f0.roots() if m == 2]
    (w,) = [v for v, m in f0.roots() if m == 1]
    for p in [7, 13] if d == 13 else [17]:
        delta = K.gen() if p == d else K(1)
        G = f(r + delta * x) * delta ** (-5)
        for P in K.primes_above(p):
            assert all(c.valuation(P) >= 0 for h in [*G, U, V, *ops[0], *ops[1]] for c in h)
            assert all(
                c.valuation(P) == 0 for c in [r, (s - r) / delta, (w - r) / delta, (s - w) / delta]
            )
            assert all(op[2][0].valuation(P) == 0 for op in ops)
    return near


def recurrence_data(d, K, ops):
    U = ops[0][0]
    V = ops[1][0] // U
    for j, op in enumerate(ops, 1):
        A, B, C = [h(4 + h.parent().gen()) for h in op]
        ell = j + 2
        assert A.degree() == ell
        for P in K.primes_above(2):
            if d == 17 and U[3].valuation(P) > 0:
                assert op[2][0].valuation(P) == 0
                assert all(c.valuation(P) >= 1 for h, i in zip(op, (2, 1, 1)) for c in h.list()[i:])
                assert V[1].valuation(P) >= 0
                y = cusp(op, 257)
                assert all(
                    c.valuation(P) == -2 * ZZ(i).factorial().valuation(2) for i, c in enumerate(y)
                )
            else:
                w = A[ell].valuation(P) - 4
                for a in range(ell):
                    assert all(
                        h[a - i].valuation(P) >= w + 2 * (ell - a)
                        for i, h in enumerate([A, B, C])
                        if a >= i
                    )
        if d == 13:
            charges = []
            for P in K.primes_above(3):
                charge = A[ell].valuation(P) - min(c.valuation(P) for h in [A, B, C] for c in h)
                charges.append(charge)
            assert sorted(charges) == [0, 1]


def real_data(d, K, ops):
    U = ops[0][0]
    V = ops[1][0] // U
    for emb in K.embeddings(AA):
        L, M = emb(U[3] / 4), emb(-V[1])
        if d == 13 and L < 1:
            assert 0 < 4 * L < QQ(1) / 1000 and -QQ(21) / 100 < M < 0
            for j, op in enumerate(ops, 1):
                c = [emb(v) for v in op[2]]
                cap = QQ(11) / 10 if j == 1 else QQ(1) / 2
                assert -cap < c[0] < 0 and all(v > 0 for v in c[1:])
                assert sum(v * 4**k for k, v in enumerate(c)) < 0
                assert cap * (1 - 4 * M) ** (j - 1) * 3 < 4 * (1 - 4 * L)
        else:
            assert max(abs(4 - a) for a in [0, QQ(1) / 4, 1 / L, 1 / M]) <= (4 if d == 13 else 5)


def sample_blocks(d, K, ops, near):
    """Exact block intervals for consecutive and displaced orders."""
    tests = 0
    for j, op in enumerate(ops, 1):
        z = taylor(op, K(4), 515)
        for p, P in near:
            valuations = [c.valuation(P) for c in z]
            for n in range(2, 513):
                m = n + j + 1
                val = min(valuations[n : m + 1])
                assert 1 - m - ZZ(m).exact_log(p) <= val <= 2 - n + ZZ(n - 1).exact_log(p)
                tests += 1
    print(f"D={d}: {tests} block intervals checked")


def inert_checks(d, f):
    """Check all rational failure centers over the quadratic residue fields through 31."""
    patterns = set()
    counts = {}
    for p in prime_range(5, 32):
        if p == d or (d, p) == (13, 7) or GF(p)(d).is_square():
            continue
        F = GF(p**2, "a")
        g = PolynomialRing(PolynomialRing(F, "u"), "x")(specialize(f, F(d).sqrt()))
        h = g ** ((p - 1) // 2)
        assert not h[p - 1] and not h[2 * p - 2]
        bad = set(h[p - 2].roots(multiplicities=False) + h[2 * p - 1].roots(multiplicities=False))
        counts[int(p)] = 0
        for b in bad:
            gb = PolynomialRing(F, "x")([z(b) for z in g])
            assert gb.is_squarefree()
            poly = HyperellipticCurve(gb).frobenius_polynomial()
            assert poly[2] % (p * p) == 0 and poly[3] % p == 0
            patterns.add((bool(h[2 * p - 1](b)), bool(h[p - 2](b))))
            counts[int(p)] += 1
    expected = {13: {5: 0, 11: 2, 19: 1, 31: 3}, 17: {5: 0, 7: 1, 11: 1, 23: 0, 29: 1, 31: 1}}
    assert counts == expected[d], counts
    print(f"D={d}: inert failure counts {counts}")
    return patterns


def constants():
    # log(x) via 2 atanh(t), reduced to 1<=x<=2.
    def lower(x):
        m = ZZ(QQ(x).floor()).exact_log(2)

        def series(y):
            t = (y - 1) / (y + 1)
            return 2 * sum(t ** (2 * i + 1) / (2 * i + 1) for i in range(16))

        return m * series(QQ(2)) + series(QQ(x) / 2**m)

    # Twice the fixed-place constants are logs of rational numbers.
    assert (lower(QQ(25 * 5119) / 27)) / 2 - QQ(23) / 6 > QQ(398) / 1000
    assert lower(16 * 9 * 15241) / 2 - QQ(23) / 6 > QQ(3467) / 1000


if __name__ == "__main__":
    total = set()
    constants()
    for d in (13, 17):
        K, u, x, f = family(d)
        ops = equations(d, K.gen(), u)
        near = local_data(d, K, u, x, f, ops)
        recurrence_data(d, K, ops)
        real_data(d, K, ops)
        sample_blocks(d, K, ops, near)
        total.update(inert_checks(d, f))
    assert total == {(True, False), (False, True), (False, False)}
