"""Finite inputs to JR3–JR5. Run under SageMath with assertions enabled."""
from sage.all import EllipticCurve, GF, HyperellipticCurve, PolynomialRing, QQ, QuadraticField


def check_order_nine():
    t = PolynomialRing(QQ, "t").fraction_field().gen()
    c0 = PolynomialRing(t.parent(), "c").fraction_field().gen()
    X = PolynomialRing(c0.parent(), "X").gen()

    def square(B, c):
        return ((1-c)*X-B)**2 + 4*(X**3-B*X**2)

    F = square(c0*(1+t), c0)
    assert (2*F*F.derivative(2)-F.derivative()**2)(c0) == 16*c0**3*(c0**2-c0*t-t**3)
    c = t**2*(t-1)
    B = c*(t**2-t+1)
    Z = -t**3*(t-1)**3
    m = -t**3+3*t**2-1
    assert Z == B-c-c**2
    assert square(B, c) == (Z+m*(X-c))**2+4*(X-c)**3
    D = -108*Z/m**3
    assert D+4 == -4*(t**2-t+1)**3*(t**3-6*t**2+3*t+1)/m**3
    # Values of M at T and of the conjugate derivative along T.
    Y = B-c
    Ybar = B-(1-c)*c-Y
    dYbar = -(m+1-c)/2
    M = Y*(Y-c*c)
    dMbar = dYbar*(Ybar-c*c)+Ybar*(dYbar-c)
    assert Ybar == c*c and M == -t**6*(t-1)**5 and dMbar == -t**6*(t-1)**2
    beta = M/(dMbar*(-3*Z/m))
    assert beta == m/(3*t**3)
    assert [D(a) for a in (2, -1, QQ(1)/2)] == [32]*3
    assert D(3) == -23328 and beta(3) == -QQ(1)/81
    print("Flex, Tate coordinates, tangent ratio and three exceptional parameters passed.")


def check_auxiliary_cubic():
    t = PolynomialRing(QQ, "t").fraction_field().gen()
    s = PolynomialRing(t.parent(), "s").fraction_field().gen()
    X = -(t+s)/(s-1)
    Y = (-t**2+s**2+t+s)/(s-1)**2
    assert Y**2+Y-X**3 == (s+t)*(t**3-3*t**2+1+3*s**3)/(s-1)**4
    E = EllipticCurve(QQ, [0, 0, 1, 0, 0])
    assert E.rank(use_database=False, algorithm="mwrank_lib", proof=True) == 0
    assert set(E.torsion_points()) == {E(0), E(0, 0), E(0, -1)}
    print("Auxiliary cubic has rank zero and exactly three rational points.")


def check_genus_four():
    k = GF(5)
    R = PolynomialRing(k, "v")
    v = R.gen()
    x = 1/v-2
    prev, cur = 2, x
    for _ in range(2, 10):
        prev, cur = cur, x*cur-prev
    f = R(v**9*(cur+34))
    assert f == 2*v**9+v**8+v**6+3*v**5+2*v**4+4*v**3+2*v+1
    assert f.is_squarefree()
    C = HyperellipticCurve(f)
    # Direct counts, including the unique point at infinity.
    counts = []
    for i in range(1, 5):
        F = GF(5**i, "a")
        g = f.change_ring(F)
        counts.append(1+sum(0 if not b.is_square() else 1 if not b else 2
                            for b in (g(a) for a in F)))
    assert counts == [9, 27, 135, 675]
    sums = [5**i+1-n for i, n in enumerate(counts, 1)]
    coeff = [QQ(1)]
    for i in range(1, 5):
        coeff.append(-sum(sums[j]*coeff[i-1-j] for j in range(i))/i)
    assert sum(coeff)+sum(5**(4-i)*coeff[i] for i in range(4)) == 1215
    J = C.jacobian()(k)
    T = J([v, R(1)])
    U = 5*J([v-1, R(1)])
    assert 9*T == 27*U == J(0)
    assert 3*T == J([v**3, 2*v**2+v+1])
    assert 9*U == J([v**4+2*v**3+2*v**2+3*v, 2*v**3+3*v**2+4*v+4])
    assert 3*T != J(0) and 9*U not in (J(0), 3*T, -3*T)
    print("F5 counts", counts, "give order 1215 with independent factors 9 and 27.")


def check_seed():
    D = QQ(-23328)
    assert -D == 2**5*3**6 and -D-4 == 4*7**3*17
    assert D/4 == (-18)**3 and (D+4)/4 == -7**3*17
    E = EllipticCurve(QQ, [0, 9, 0, -6*D, D**2])
    assert E.rank(use_database=False, algorithm="mwrank_lib", proof=True) == 0
    points = E.torsion_points()
    assert len(points) == 9
    values = {P[0]/D for P in points if P != E(0)}
    assert values == {QQ(0), QQ(1)/36, -QQ(1)/27, -QQ(1)/6}
    assert all(not (1-4*v).is_square() for v in values if v)
    F = E.division_polynomial(3)
    X = F.parent().gen()
    q = X**3+12*X**2+279936*X+2176782336
    assert F == 3*X*q and q.change_ring(GF(13)).is_irreducible()
    K = QuadraticField(-3, "r")
    r = K.gen()
    A = -D-4
    E2 = EllipticCurve(K, [0, 9, 0, -6*A, A**2])
    P = E2(-1372, 24696*r)
    assert 3*P == E2(0)
    m = (3*P[0]**2+18*P[0]-6*A)/(2*P[1])
    assert m == -37*r
    ratio = (A-P[1]+m*P[0])/(A+P[1]-m*P[0])
    zeta = (-1-r)/2
    assert ratio == zeta*((1-3*r)/(1+3*r))**3 and zeta**3 == 1
    assert (1+D/4) % 8 == 1 and (D/4).valuation(2) == 3
    print("Seed rank, torsion, two quotients, conjugate tangent evaluation and bad primes passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this certificate")
    check_order_nine()
    check_auxiliary_cubic()
    check_genus_four()
    check_seed()
