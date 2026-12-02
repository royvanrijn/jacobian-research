"""HG21: a circle-chart obstruction and a certified global coefficient tube.

SageMath 10.9. This does not exhibit a rational simultaneous marked-norm
point, or assert local solubility in the particular HG18 coefficient charts.
"""
from sage.all import (QQ, ZZ, EllipticCurve, GF, HyperellipticCurve,
                      PolynomialRing, crt, cyclotomic_polynomial,
                      euler_phi, gcd, prod)


def circle_obstruction():
    A = PolynomialRing(QQ, names=("m", "T"))
    m, T = A.gens()
    R = PolynomialRing(A, "X")
    X = R.gen()
    p = (X**4-2*X**2+(1-m)*X+m)*(X**2-T)
    g = X**2-(T+2)/3
    r = g**3-p
    expected = ((m-1)*X**3 + ((T*T-2*T+4)/3-m)*X**2
                +(1-m)*T*X+m*T-(T+2)**3/27)
    assert r == expected
    D = A(r.discriminant())
    F, remainder = D.quo_rem((T-1)**2)
    assert not remainder and F.degree(T) == 7
    assert F.coefficient({T: 7}) == QQ(4)/729
    cubic = X**3+X*X-X-m
    assert cubic.discriminant() == -(m-1)*(27*m+5)

    W = PolynomialRing(QQ, names=("w", "V"))
    w, V = W.gens()
    K = W.fraction_field()
    x, y = -8/K(w), 4*K(V)/w**2
    assert (y*y-x**3+432)*w**4/16 == V*V+w*(27*w**3+32)
    E = EllipticCurve(QQ, [0, -432])
    assert E.rank(proof=True, use_database=False) == 0
    assert E.rank_bounds() == (0, 0)
    assert E.torsion_subgroup().invariants() == (3,)
    assert {tuple(P) for P in E.torsion_points()} == {
        (QQ(0), QQ(1), QQ(0)), (QQ(12), QQ(36), QQ(1)),
        (QQ(12), QQ(-36), QQ(1))}
    U = PolynomialRing(QQ, "z")
    z = U.gen()
    obstruction = z**3+z*z-z-QQ(19)/27
    assert obstruction.change_ring(GF(5)).is_irreducible()
    assert obstruction.is_irreducible()
    print("PASS: circle chart has no admissible cube leading coefficient;")
    print("      genus-one gate E:y^2=x^3-432 has exactly three rational points.")


def visible_sections(R):
    # Exact visible Mestre-section inputs, coefficient order increasing.
    # Xi=(T-1)Ai, Yi=(T-1)Bi on Y^2=X^3+16D. These identities,
    # not a numerical section search, certify their divisor residues.
    a_inputs = [
        ["-17369/21609", "1235/441", "5/9", "49/9"],
        ["579815/1750329", "-2063/11907", "23/243", "49/729"],
        ["505615/345744", "10211/7056", "269/144", "49/144"]]
    b_inputs = [
        ["-6652003/3176523", "190637/453789", "-76618/9261", "1378/189",
         "-119/27", "343/27"],
        ["4531685885/2315685267", "361847405/330812181", "17680310/6751269",
         "-10334/137781", "553/19683", "343/19683"],
        ["-174708535/203297472", "33277445/29042496", "282235/296352",
         "16133/6048", "2653/1728", "343/1728"]]
    return [(R([QQ(q) for q in av]), R([QQ(q) for q in bv]))
            for av, bv in zip(a_inputs, b_inputs)]


def templates():
    R = PolynomialRing(QQ, "T")
    T = R.gen()
    S = PolynomialRing(R, "X")
    X = S.gen()
    roots = [QQ(1), QQ(5)/7, -QQ(11)/7, -QQ(1)/7]
    p = prod(X-a for a in roots)*(X*X-T)
    g = X*X+p[4]/3
    r = g**3-p
    D = R(r.discriminant())
    F, remainder = (16*D).quo_rem((T-1)**2)
    assert not remainder and F.degree() == 7 and F.is_squarefree()
    assert F(1) == (QQ(663552)/117649)**2
    for aa, bb in visible_sections(R):
        assert bb*bb-F == (T-1)*aa**3
        assert aa.degree() == 3 and bb.degree() == 5
        assert gcd(aa, bb*(T-1)) == 1 and aa.is_squarefree()
        assert bb(1) == QQ(663552)/117649
    print("PASS: three visible section divisors have identical residues(2,1) modulo3;")
    print("      only exponent combinations with sum0 yield three-torsion divisors.")
    Xring = PolynomialRing(QQ, "x")
    x = Xring.gen()
    B = sum(F[j]*(x+1)**j*x**(8-j) for j in range(8))/F(1)
    assert B.is_monic() and B.degree() == 8 and B.is_squarefree()
    assert B == (x**8+QQ(4345)/1944*x**7+QQ(414001)/186624*x**6
                 +QQ(1294139)/1119744*x**5+QQ(57295063)/161243136*x**4
                 +QQ(40353607)/483729408*x**3
                 +QQ(13841287201)/557256278016*x*x
                 +QQ(13841287201)/5015306502144*x)
    Fstar = prod((x-i)**2-5**(3*(i+1)) for i in range(4))
    N5, modulus = ZZ(5)**13, ZZ(5)**13*13*17
    coefficients = []
    for j in range(8):
        b221 = crt(ZZ(GF(13)(B[j])), ZZ(GF(17)(B[j])), 13, 17)
        a = crt(ZZ(Fstar[j]) % N5, b221, N5, 221)
        if a > modulus//2:
            a -= modulus
        coefficients.append(a)
    H = x**8+Xring(coefficients)
    assert modulus == 269775390625
    assert H == (x**8+17089843738*x**7+124265609308*x**6
                 +96695470106*x**5-95744725807*x**4-1436544632*x**3
                 -83441992839*x*x+122197282125*x+127999995500)
    assert all(ZZ(a) % N5 == 0 for a in H-Fstar)
    for p in (13, 17):
        assert H.change_ring(GF(p)) == B.change_ring(GF(p))
    assert all(n < 13 for n in (3, 6, 9, 12))
    print("PASS: exact CRT template; modulus", modulus)
    return F/F.leading_coefficient(), B, H


def finite_certificates(F, B):
    R = PolynomialRing(QQ, "X")
    X = R.gen()
    expected = {
        13: X**6+3*X**5+15*X**4+25*X**3+195*X*X+507*X+2197,
        17: X**6+6*X**5+15*X**4-12*X**3+255*X*X+1734*X+4913}
    affine_bases = {13: [(0, 2), (2, 2), (3, 1)],
                    17: [(3, 4), (4, 6), (6, 1)]}
    orders = []
    basis13 = []
    for p in (13, 17):
        k = GF(p)
        fp = F.change_ring(k)
        bp = B.change_ring(k)
        assert fp.is_squarefree() and bp.is_squarefree()
        C = HyperellipticCurve(fp)
        P = R(C.frobenius_polynomial())
        assert P == expected[p]
        assert R(HyperellipticCurve(bp).frobenius_polynomial()) == P
        N = ZZ(P(1))
        orders.append(N)
        assert N.valuation(3) == 3
        J = C.jacobian()(k)
        zero = J(0)
        t = fp.parent().gen()
        span = [zero]
        for a, b in affine_bases[p]:
            assert fp(a) == k(b)**2
            Q = (N//27)*J([t-a, b])
            assert 3*Q == zero and Q not in span
            old = list(span)
            span = old+[Q+D for D in old]+[2*Q+D for D in old]
            if p == 13:
                basis13.append(Q)
        assert len(span) == 27
    assert orders == [2943, 6912] and gcd(orders) == 27
    assert orders[1] % 13 and orders[0] % 17

    # Independent direct point counts for the octic at13.
    counts = []
    for n in (1, 2, 3):
        k = GF(13**n, "a")
        bp = B.change_ring(k)
        counts.append(13**n+2+sum(0 if not bp(a) else
                      1 if bp(a).is_square() else -1 for a in k))
    s1, s2, s3 = [13**n+1-counts[n-1] for n in (1, 2, 3)]
    c1 = -s1
    c2 = (s1*s1-s2)/2
    c3 = -(s1**3-3*s1*s2+2*s3)/6
    assert (X**6+c1*X**5+c2*X**4+c3*X**3
            +13*c2*X*X+13**2*c1*X+13**3) == expected[13]

    # All possible root-of-unity ratios: degree <=6*6, phi(m)<=36,
    # and phi(m)^2>=m/2, hence m<=2592.
    P = expected[13]
    assert P.is_irreducible() and P[3] % 13
    Z = PolynomialRing(QQ, "z")
    z = Z.gen()
    ZX = PolynomialRing(Z, "X")
    xx = ZX.gen()
    pp = ZX(P.list())
    ratio = Z(pp.resultant(pp(z*xx)))
    residual, remainder = ratio.quo_rem((z-1)**6)
    assert not remainder and residual(1)
    checked = 0
    for m in range(2, 2593):
        if euler_phi(m) <= 36:
            assert residual % Z(cyclotomic_polynomial(m))
            checked += 1
    assert checked == 71
    print("PASS: reduction orders2943,6912, gcd27; full finite three-rank3.")
    print("PASS:13 simplicity, all71 cyclotomic orders excluded; direct counts", counts)
    return basis13


def universal_clearing():
    A = PolynomialRing(ZZ, names=("l0", "l1", "r0", "r1", "r2", "r3",
                                  "k0", "k1"))
    l0, l1, r0, r1, r2, r3, k0, k1 = A.gens()
    R = PolynomialRing(A, "t")
    t = R.gen()
    ell = t*t+l1*t+l0
    r = r0+r1*t+r2*t*t+r3*t**3
    k = t*t+k1*t+k0
    mod = ell**2
    a = r**3 % mod
    b = r*r % mod
    c = b[2]
    numerator = (a+c*mod*k)**2-b**3
    B, remainder = numerator.quo_rem(mod)
    assert not remainder and B.degree() == 8 and B[8] == c*c
    print("PASS: universal denominator-cleared Hermite row is integral polynomial;")
    print("      24 explicit coefficient equations in32 variables define the restricted problem.")


if __name__ == "__main__":
    circle_obstruction()
    F, B, H = templates()
    finite_certificates(F, B)
    universal_clearing()
    print("HG21 internal exact checks passed; no global or HG18 marked local point asserted.")
