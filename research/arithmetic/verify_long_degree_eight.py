"""Exact QR10 elimination and degree-eight controls. Run with sage -python."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product

from sage.all import Conic, GF, QQ, PolynomialRing, matrix, prod
from verify_long_degree_six import (CUBICS, D, R, assignments, conjugate_fibres,
                                    rational_labels, separate_labels, x)

if not __debug__:
    raise RuntimeError("Enable assertions for the exact checks")


@lru_cache(None)
def projective_quadratics(p, n):
    """Columns are the degree-two monomials at every point of P^(n-1)."""
    assert (p == 11 and 1 <= n <= 5) or (p == 29 and n == 3)
    points = [[0]*i+[1]+list(z) for i in range(n)
              for z in product(range(p), repeat=n-1-i)]
    assert len(points) == (p**n-1)//(p-1)
    return matrix(GF(p), [[z[i]*z[j] for z in points]
                          for i, j in combinations_with_replacement(range(n), 2)])


def values(p, P, Q, c):
    """Check all coordinates, including points where a leading coefficient drops."""
    Z = P.base_ring()
    mon = [a*b for a, b in combinations_with_replacement(Z.gens(), 2)]
    forms = [c]+[h[i] for h in (P, Q) for i in range(9)]
    assert all(not f or (f.is_homogeneous() and f.degree() == 2) for f in forms)
    coeff = matrix(QQ, [[f.monomial_coefficient(a) for a in mon] for f in forms])
    assert coeff.denominator() % p
    values = coeff.change_ring(GF(p))*projective_quadratics(p, Z.ngens())
    T = PolynomialRing(GF(p), "x")
    for row in values.transpose().rows():
        if row[0]:
            continue
        assert any(row[1:])  # P and Q never both vanish identically on this locus.
        if not (row[9] or row[18]):
            continue
        u, v = T(list(row[1:10])), T(list(row[10:]))
        if u.gcd(v).degree() == 0:
            yield u, v


def two_odd_roots_at_most(h, degree):
    """A quadratic times a square can lose its two odd roots on reduction."""
    assert h and degree >= h.degree() and degree % 2 == 0
    infinity = degree-h.degree()
    # The affine square factor divides gcd(h,h'), even in positive characteristic.
    if infinity//2+h.gcd(h.derivative()).degree() < (degree-2)//2:
        return False
    return infinity % 2 + sum(f.degree() for f, m in h.factor() if m % 2) <= 2


def survives(p, args, P, Q, c):
    labels, _, factors, (i, j) = args
    T = PolynomialRing(GF(p), "x")
    if i == j:
        F = T(factors[i])
        if i:
            e = GF(p)(labels[i])
        degree = 8
    else:
        assert (i, j) == (2, 3)
        F = T([QQ(a) for a in factors[2]*factors[3]])
        degree = 16
    for u, v in values(p, P, Q, c):
        if i == j:
            H = u-e*v if i else v
        else:
            H = u**2+224*u*v+16384*v**2
        h, rem = H.quo_rem(F)
        assert not rem
        if two_odd_roots_at_most(h, degree-F.degree()):
            return True
    return False


def candidates(c, H):
    """Verify a full parametrization and take the binary discriminant on it."""
    assert c and c.parent().ngens() == 3
    forms = Conic(QQ, c).parametrization()[0].defining_polynomials()
    z = [R(f(x, 1)) for f in forms]
    assert all(f.degree() <= 2 for f in z) and not c(*z)
    assert matrix(QQ, [[f[i] for i in range(3)] for f in z]).det()
    T = PolynomialRing(R, "t")
    h = T([a(*z) for a in H])
    g = h.derivative()
    k = 8*h-T.gen()*g
    assert max(g.degree(), k.degree()) <= 7
    # Resultant of the two binary septics in the source variable.
    disc = matrix(R, 14, 14, lambda i, j:
                  (g if i < 7 else k)[j-i%7] if 0 <= j-i%7 <= 7 else 0).det()
    assert disc and disc.degree() <= 56
    for u in disc.roots(multiplicities=False):
        yield [f(u) for f in z]
    if disc.degree() < 56:
        yield [f[2] for f in z]


def finish(j, args, P, Q, c, counts):
    labels, _, factors, (i, k) = args
    assert j in (0, 1, 2) and i == k and i and factors[i] == 1
    for z in candidates(c, P-labels[i]*Q):
        counts["roots"] += 1
        p, q = (R([a(*z) for a in f]) for f in (P, Q))
        if max(p.degree(), q.degree()) != 8 or p.gcd(q).degree():
            continue
        H = p*q*(p**2+CUBICS[j][2]*p*q+CUBICS[j][1]*q**2)
        odd = prod([a for a, m in H.factor() if m % 2], R.one())
        assert odd == D.monic()
        counts["old"] += 1


def controls():
    for p in (11, 29):
        d = D.change_ring(GF(p))
        assert d.degree() == 8 and d.is_squarefree() and not d.roots()
        for j in (0, 1, 2, 6):
            assert CUBICS[j].discriminant() % p
        assert two_odd_roots_at_most(d.parent()(1), 8)
        assert two_odd_roots_at_most(d.parent().gen()**7, 8)
        assert not two_odd_roots_at_most(d, 8)
    # QR4 reflected section, followed by each rational two-isogeny out of E_0.
    for t, b in ((x, 16*x**2+7), ((x-1)/(3*x+1), 79*x**2+10*x+23),
                 ((-x-1)/(1-3*x), 79*x**2-10*x+23)):
        u = (1+5*t**2)/(1+t**2)
        X = -80*(u+3)**2/((u+1)*(u-5))-120
        assert (CUBICS[0](X)/(-D*b)).is_square()
        for root, j in ((-128, 1), (-120, 6), (0, 7)):
            cubic = CUBICS[0](x+root)
            a, m = cubic[2], cubic[1]
            Z = X-root
            f = Z+a+m/Z
            assert CUBICS[j](f) == CUBICS[0](X)*(1-m/Z**2)**2
            assert max(f.numerator().degree(), f.denominator().degree()) == 8


def main():
    controls()
    # Assignments, constants, kernel dimensions 0..5, survivors at 11 and 29,
    # rational discriminant zeros and coprime maps with the old branch set.
    expected = {
        (0, False): (210, 126, 0, 189, 135, 342, 54, 0, 37, 4, 6, 6),
        (1, False): (210, 126, 0, 189, 138, 339, 54, 0, 37, 12, 30, 12),
        (2, False): (210, 114, 0, 93, 99, 330, 54, 0, 37, 6, 12, 6),
        (6, False): (48, 15, 0, 45, 69, 48, 6, 0, 0, 0, 0, 0),
        (6, True): (32, 64, 0, 0, 0, 64, 0, 48, 6, 0, 0, 0),
    }
    for (j, separate), want in expected.items():
        counts = Counter()
        solve = separate_labels if separate else conjugate_fibres if j == 6 else rational_labels
        for args in assignments(j, degree=8):
            i, k = args[-1]
            if (i != k) != separate:
                continue
            counts["assignments"] += 1
            for P, Q, c in solve(*args, counts, degree=8):
                assert max(P.degree(), Q.degree()) <= 8
                for p in (11, 29):
                    if not survives(p, args, P, Q, c):
                        break
                    counts[p] += 1
                else:
                    finish(j, args, P, Q, c, counts)
        keys = ["assignments", "classes", 0, 1, 2, 3, 4, 5, 11, 29, "roots", "old"]
        row = tuple(counts[k] for k in keys)
        assert row == want, (row, want)
        print(j, "separate" if separate else "together", row, flush=True)
    print("QR10: no degree-eight connected-kernel map. Nine factored controls verified.")


if __name__ == "__main__":
    main()
