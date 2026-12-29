"""Finite inputs for VF2–VF4. Run with sage -python, without optimization."""
from sage.all import GF, HyperellipticCurve, PolynomialRing, QQ, ZZ


def G(t):
    return t**8 - 24*t**6 + 168*t**5 - 272*t**4 - 48*t**2 + 192*t + 64


def H(t):
    return t**4 - 12*t**2 + 84*t - 136


def L(u):
    t = u**3
    return t**4 + 8 - 12*t + 6*(4*t - 2*t**2)*u


def check_identities():
    ring = PolynomialRing(QQ, "u")
    u = ring.gen()
    f = G(u)
    assert f.is_squarefree() and f(2) == 0
    assert (f(0), f(1), f(4)) == (64, 81, 264**2)
    assert (H(0), H(1), H(2), H(4), L(0), L(1)) == (-136, -63, 0, 264, 8, 9)
    assert H(u)**2 - f == 144*(u-4)**3*(u-2)
    t = u**3
    norm = -24*t*(u-1)*(t-2)*(u**4+2)**3
    assert L(u)**2 - G(t) == norm
    assert G(t).gcd(norm).monic() == t-2
    assert (u**4+2).gcd(t*(u-1)*(t-2)) == 1
    assert G((1+3*u**3)**3).is_squarefree()
    # Coefficients of the ratios at the positive infinity and at u=1.
    assert 4 / QQ(144) == QQ(1)/36 and 4 / QQ(norm.leading_coefficient()) == -QQ(1)/6
    assert 18**2 / QQ(norm.derivative()(1)) == QQ(1)/2
    assert QQ(H(1)+9)/(H(1)-9) == QQ(3)/4
    assert (QQ(3)/4) / (QQ(1)/36) == 3**3
    # At t=0 the signed pair is not divisible by three on the base.
    field = GF(7)
    S = PolynomialRing(field, "x")
    x = S.gen()
    h = S(G(2+1/x)*x**8)
    assert h.degree() == 7 and h.is_squarefree()
    curve = HyperellipticCurve(h)
    jac = curve.jacobian()(field)
    zero = jac(0)
    N = curve.frobenius_polynomial()(1)
    point = jac([x+field(1)/2, S(field(8)*(-field(1)/2)**4)])
    assert N == 702 and (N//3)*(2*point) != zero
    # Frobenius at 5 and the possible quadratic character over Q(zeta_3).
    p = GF(5)
    z = PolynomialRing(p, "z").gen()
    assert G(z).is_squarefree()
    poly = HyperellipticCurve(G(z)).frobenius_polynomial()
    assert poly(1) == 352 and poly(-1) % 3
    print("Both identities, boundary values, base Frobenius at 5 and order test at 7 passed.")


def check_local():
    u = PolynomialRing(QQ, "d").gen()
    reduced = G((1+3*u)**3) / 81
    assert all(x in ZZ and ZZ(x) % 9 == 0
               for x in (reduced - (1+4*u+4*u**2-3*u**4)).list())
    assert {ZZ(reduced(d)) % 9 for d in (1, 4, 7)} == {6}
    # Check unit congruences used in the written case split.
    for a in range(1, 32, 2):
        assert G(a**3) % 8 == 1 and H(a**3) % 4 == L(a) % 4 == 1
    for a in range(0, 32, 2):
        assert G(a**3) % (64*8) == 64
        assert H(a**3) % 32 == 24 and L(a) % 32 == 8
    for a in range(-1, 26, 3):
        assert G(a**3) % 27 == 9
        assert H(a**3) % 9 == L(a) % 9 == 3
    for a in (1, 10, 19):
        assert G(a**3) % 243 == 81 and (a**4+2) % 9 == 3
        assert H(a**3) % 27 == 18 and L(a) % 27 == 9
    # Row lines are represented by slopes, with None for a vertical line.
    two = [{2, None}, {1}, {0}]
    three = [{0, 2}, set(), {0, 1}]
    loss = [[1 if j == 1 or two[i] & three[j] else 2 for j in range(3)]
            for i in range(3)]
    assert loss == [[1, 1, 2], [2, 1, 1], [1, 1, 1]]
    extra = [[1 if None in two[i] and (j == 1 or None in three[j]) else 2
              for j in range(3)] for i in range(3)]
    assert extra == [[2, 1, 2], [2, 2, 2], [2, 2, 2]]
    print("Extra vertical row:", extra)
    print("Local congruences and scale table passed:", loss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate.")
    check_identities()
    check_local()
