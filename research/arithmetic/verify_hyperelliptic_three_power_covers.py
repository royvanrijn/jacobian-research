"""Finite inputs to the octic and decic tower proofs. Run with SageMath 10.9."""
from sage.all import GF, HyperellipticCurve, PolynomialRing, ZZ
from verify_lyw_degree_ten_mirror_slice import F_COEFFS, Y_COEFFS


def reduced_quotient(prime, plus):
    """Quotients for c=3/7, with the plus quotient moved to an odd model."""
    field = GF(prime)
    ring = PolynomialRing(field, "x")
    x = ring.gen()
    s = (field(3)/7)**2 * x**3
    a = 49*s**4 + 750*s**3 - 2403*s**2 + 27000*s + 63504
    assert prime % 9 == 8 and a.degree() == 12 and (x*a).is_squarefree()
    if plus:
        assert a(54) == 0
        f = sum(a[i]*(54*x+1)**i * x**(12-i) for i in range(13))
    else:
        f = x*a
    assert f.degree() == (11 if plus else 13) and f.is_squarefree()
    curve = HyperellipticCurve(f)
    order = ZZ(curve.frobenius_polynomial()(1))
    assert order.valuation(3) == 5
    jac = curve.jacobian()(field)

    def point(u, v):
        assert f(u) == field(v)**2
        return jac([x-u, ring(v)])

    return point, jac(0), order // 3**5


def check_basis(first, second, zero):
    """The last nonzero triples generate distinct order-three lines."""
    assert first != zero and 3*first == zero
    assert second != zero and 3*second == zero
    assert first != second and first != -second


def check_plus():
    point, zero, cofactor = reduced_quotient(89, True)
    assert cofactor == 28172800
    # v=54+1/x, new ordinate x^6 R. The two plus branches map as follows.
    field = GF(89)
    assert -1/field(54) == 28 and field(252)*28**6 == 3
    assert 7*(field(3)/7)**4 == 28
    at_zero, at_infinity = point(28, 3), point(0, 28)
    boundary = -4*(at_zero + at_infinity)
    generator = cofactor*at_infinity
    check_basis(27*generator, boundary, zero)
    # A dependent second point must be rejected.
    try:
        check_basis(27*generator, -27*generator, zero)
    except AssertionError:
        pass
    else:
        raise AssertionError("accepted the same order-three line twice")
    print("A at 89: C81 x C3, projected boundary generates the C3 summand.")


def check_minus():
    point, zero, cofactor = reduced_quotient(17, False)
    assert cofactor == 79520
    first = cofactor*point(1, 2)
    second = cofactor*point(3, 3)
    check_basis(9*first, 3*second, zero)
    print("B at 17: C27 x C9.")


def check_decic():
    field = GF(179)
    ring = PolynomialRing(field, "x")
    x = ring.gen()
    f = ring(F_COEFFS)
    assert f.degree() == 10 and f.is_squarefree() and not f(0).is_square()
    assert field(Y_COEFFS[0][-1]) == 45 and f.leading_coefficient() == field(45)**2
    h = f(x**3)
    assert h(65) == 0
    g = sum(h[i]*x**(30-i)*(65*x+1)**i for i in range(31))
    assert g.degree() == 29 and g.is_squarefree()
    curve = HyperellipticCurve(g)
    order = ZZ(curve.frobenius_polynomial()(1))
    cofactor = ZZ(1846164989767130889933224512)
    assert cofactor % 3 and order == 3**9 * cofactor
    jac = curve.jacobian()(field)
    zero = jac(0)
    span = [zero]
    # Coordinates on the odd model, then exact order after removing the cofactor.
    for u, v, size in [(3, 3, 9), (6, 45, 9), (10, 65, 9), (13, 84, 9), (0, 45, 3)]:
        assert g(u) == field(v)**2
        point = cofactor * jac([x-u, ring(v)])
        top = (size // 3) * point
        assert 3*top == zero and top not in span
        span = [old + step for old in span for step in (zero, top, -top)]
    assert len(span) == 3**5
    print("Decic cover at 179: C9^4 x C3, infinity generates the C3 after projection.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization to retain assertions.")
    check_plus()
    check_minus()
    check_decic()
