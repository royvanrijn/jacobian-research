"""Finite inputs to NS2–NS4. Run with sage -python and assertions enabled."""
from sage.all import GF, QQ, EllipticCurve, HyperellipticCurve, PolynomialRing


def g(t):
    return t*((2-t)/(2*t-1))**3


def S(t):
    return t*(2-t**3)/(2*t**3-1)


def check_maps():
    t = PolynomialRing(QQ, "t").fraction_field().gen()
    assert g(t**3) == S(t)**3
    assert g(t)-1 == -(t-1)*(t+1)**3/(2*t-1)**3
    assert S(t)-1 == -(t-1)*(t+1)**3/(2*t**3-1)
    assert g(t).derivative() == -2*(t-2)**2*(t+1)**2/(2*t-1)**4
    assert S(t).derivative() == -2*(t**3+1)**2/(2*t**3-1)**2
    z = PolynomialRing(t.parent(), "z").gen()
    for poly in (z**3-t, 1-(1-z)**3-t, z**3-t*(z**3+(1-z)**3)):
        assert poly.is_monic() and poly.degree() == 3
        assert -poly(0) == t and poly(1) == 1-t
    print("Both degree-four maps and all three monic norm identities passed.")


def check_seed():
    q = QQ(30)
    k = q**2-1
    E = EllipticCurve([0, k**2])
    R = E([k, q*k])
    D = 2*R
    P = 3*R
    b = P[0]
    w = P[1]/k
    a = w**2-1
    assert b == QQ(8012699)/90601 and w == QQ(33399143910)/24516539999
    assert b**3 == k**2*a and a not in (0, -1)
    assert len({R[0], D[0], b, QQ(0)}) == 4 and R[1]*D[1]*P[1] != 0
    tangent = 3*k**2/(2*q*k)
    chord = (D[1]-R[1])/(D[0]-k)

    def m(x, y):
        return (y-q*k-tangent*(x-k))*(y-q*k-chord*(x-k))

    assert m(k, q*k) == m(D[0], -D[1]) == m(D[0], D[1]) == m(b, -P[1]) == 0
    assert m(b, P[1]) != 0 and m(0, k)*m(0, -k) != 0
    x = PolynomialRing(QQ, "x").gen()
    # Along the negative branch Y'(b) = -3 b^2/(2 k w).
    derivative = m(x, -k*w-3*b**2*(x-b)/(2*k*w)).derivative()(b)
    alpha = m(0, k)/m(0, -k)
    beta = m(b, k*w)/(-8*b*derivative)
    assert alpha == QQ(112201)/64201
    assert beta == QQ(92958567826740840675)/918249119974539342004
    assert (w+1)/(w-1) == (QQ(53*73)/(19*109))**3
    for p, values in [(2, (2, 0)), (19, (-3, -1))]:
        assert ((4/a).valuation(p), alpha.valuation(p)) == values
    assert beta.valuation(5) == 2

    F = GF(13)
    t = PolynomialRing(F, "t").gen()
    f = (2*t-1)*((2*t-1)**3 + F(a)*t*(2-t)**3)
    assert f.degree() == 5 and f.is_squarefree()
    poly = HyperellipticCurve(f).frobenius_polynomial()
    X = poly.parent().gen()
    assert poly == X**4 - 22*X**2 + 169 and poly(1) == 148
    print("Triple, two line functions, evaluation coefficients and Frobenius at 13 passed.")
    return a


def check_place(a):
    p = 31
    u = QQ(20)
    assert a.valuation(p) == -2 and S(u).valuation(p) == 1
    assert (a*S(u)**3).valuation(p) == 1
    F = GF(p)
    residues = [F(v)**10 for v in (u, 1-u, u/(1-u))]
    assert residues == [5, 25, 25] and all(v != 1 for v in residues)
    # A bad choice keeps the first two tests but fails for the third map.
    assert F(7)**10 != 1 and F(1-7)**10 != 1 and (F(7)/F(1-7))**10 == 1
    print("All three noncube tests at 31 passed. The control at 7 fails the ratio test.")


def check_other_words(a):
    w = QQ(33399143910)/24516539999
    mirror = -a/(1+a)
    assert (4/mirror).valuation(5) == 2 and (4/mirror).valuation(19) == -3
    assert (4/a).valuation(5) == 0
    F = GF(17)
    m = F(mirror)
    E = EllipticCurve([0, m**2])
    P = E(m, m/F(w))
    assert E.order() == 18 and P.order() == 9
    # On AA use the odd polynomial model with ordinate y*(2*x^9-1)^2.
    F = GF(41)
    ring = PolynomialRing(F, "x")
    x = ring.gen()
    num, den = x**3*(2-x**9), 2*x**9-1
    f = den*(den**3+F(a)*num**3)
    assert f.degree() == 45 and f.is_squarefree()
    curve = HyperellipticCurve(f)
    N = curve.frobenius_polynomial()(1)
    assert N == 277854750140808010319518862868480000 and N.valuation(3) == 3
    jac = curve.jacobian()(F)
    U = (N//27)*jac([x-1, ring(F(w))])
    D = (N//27)*jac([x, ring(1)]) - 2*U
    assert 9*U == jac(0) and 3*U != jac(0)
    assert 3*D == jac(0) and D not in [jac(0), 3*U, -3*U]
    print("B quotient at 17 and independent orders 9 and 3 on AA at 41 passed.")
    for p, r, coeff in [(31, 20, a), (229, 79, mirror)]:
        r = QQ(r)
        z = 1/(1-r)
        assert coeff.valuation(p) == -2 and (r**3-2).valuation(p) == 1
        assert S(r).valuation(p) == 1
        t = z**3/(z**3+(1-z)**3)
        assert (1-t-2).valuation(p) == 1 and g(1-t).valuation(p) == 3
        F = GF(p)
        for u in (r, 1-r, z, 1-z):
            assert all(F(v)**((p-1)//3) != 1 for v in (u, 1-u, u/(1-u)))
    print("Local inputs for all three initial choices at 31 and 229 passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate.")
    check_maps()
    a = check_seed()
    check_place(a)
    check_other_words(a)
