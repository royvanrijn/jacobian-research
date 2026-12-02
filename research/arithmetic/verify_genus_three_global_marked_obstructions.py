"""HG23: exact arithmetic and delimited obstructions to global marking.

Run with SageMath 10.9:
    sage -python research/arithmetic/verify_genus_three_global_marked_obstructions.py

All retained calculations are exact. No p-adic reconstruction or bounded
point search is a proof input. The HG21 finite certificates and HG18
Hermite chart are reused. The global exact [3,3,3] target remains open.
"""
from itertools import combinations
from sage.all import (QQ, ZZ, GF, EllipticCurve, HyperellipticCurve,
                      NumberField, PolynomialRing, PowerSeriesRing,
                      block_matrix, gcd, matrix, prod, vector, zero_matrix)
from verify_genus_three_cubic_global_intersection import (
    templates, visible_sections, finite_certificates)
from verify_genus_three_cubic_marked_norms import seed_chart, hermite_row


def node_arithmetic():
    Fmonic, B, _ = templates()
    finite_certificates(Fmonic, B)
    R = PolynomialRing(QQ, "T")
    T = R.gen()
    S = PolynomialRing(R, "X")
    X = S.gen()
    roots = [QQ(1), QQ(5)/7, -QQ(11)/7, -QQ(1)/7]
    p = prod(X-a for a in roots)*(X*X-T)
    r = (X*X+p[4]/3)**3-p
    a, b, c, d = [r[j] for j in (3, 2, 1, 0)]
    delta = R(r.discriminant())
    U = b*b-3*a*c
    V = 2*b**3-9*a*b*c+27*a*a*d
    assert V*V+27*a*a*delta == 4*U**3
    F = 16*delta//(T-1)**2
    scale = QQ(8)/27
    assert F/scale**2 == Fmonic
    assert U.degree() == 4 and V.degree() == 6
    assert U.is_squarefree() and gcd(U, V*(T-1)) == 1

    def classes(k, z):
        Rt = PolynomialRing(k, "T")
        t = Rt.gen()
        ff = Rt(Fmonic)
        J = HyperellipticCurve(ff).jacobian()(k)
        zero = J(0)
        divisors, visible = [], []
        for aa, bb in visible_sections(R):
            assert bb*bb-F == (T-1)*aa**3
            q = Rt(aa).monic()
            value = (Rt(bb)/k(scale)) % q
            assert (value*value-ff) % q == 0
            divisors.append(J([q, value]))
            visible.append((q, Rt(bb)/k(scale)))
        R1, R2 = divisors[1]-divisors[0], divisors[2]-divisors[0]
        plus = J([t-1, k(QQ(663552)/117649/scale)])
        assert plus != zero and all(3*P == -plus for P in divisors)
        ell = z*Rt(2*a/9)*(t-1)
        assert Rt(V)**2-ff*ell*ell == 4*Rt(U)**3
        q = Rt(U).monic()
        value = (-Rt(V)*ell.inverse_mod(q)) % q
        assert (value*value-ff) % q == 0
        A = J([q, value])
        # Direct Weil evaluations on disjoint divisors. R_i=D_i-D_0
        # has principal function (Y-B_i)/(Y-B_0); A=D_U-4W has
        # principal function V+ell*Y. At W the former is the ratio
        # of the leading coefficients of B_i,B_0. There are no
        # shared-support signs in these two evaluations.
        assert all(q.gcd(aq) == 1 for aq, _ in visible)
        norms = [aq.resultant((Rt(V)+ell*bb) % aq) for aq, bb in visible]
        assert all(norms)
        for i in (1, 2):
            at_u = q.resultant((value-visible[i][1]) % q)
            at_u /= q.resultant((value-visible[0][1]) % q)
            at_w = visible[i][1].leading_coefficient()/visible[0][1].leading_coefficient()
            pairing = at_u/at_w**4/(norms[i]/norms[0])
            assert pairing == 1
        pts = [R1, R2, A]
        assert all(P != zero and 3*P == zero for P in pts)
        span = [i*R1+j*R2+k*A for i in range(3)
                for j in range(3) for k in range(3)]
        assert len({(tuple(P[0].list()), tuple(P[1].list()))
                    for P in span}) == 27
        return pts

    Z = PolynomialRing(QQ, "z")
    K = NumberField(Z.gen()**2+3, "z")
    z = K.gen()
    pts, conjugates = classes(K, z), classes(K, -z)
    assert conjugates == [pts[0], pts[1], -pts[2]]
    classes(GF(13), GF(13)(6))
    assert len((Z.gen()**2+3).change_ring(GF(13)).roots()) == 2
    assert (Z.gen()**2+3).change_ring(GF(17)).is_irreducible()
    P13 = HyperellipticCurve(Fmonic.change_ring(GF(13))).frobenius_polynomial()
    P17 = HyperellipticCurve(Fmonic.change_ring(GF(17))).frobenius_polynomial()
    orders = ZZ(P13(1)), ZZ(P17(1)*P17(-1))
    assert orders == (2943, 23887872) and gcd(orders) == 27
    assert orders[0] % 17 and orders[1] % 13
    print("PASS HG23a: exact K torsion C3^3; conjugation diag(1,1,-1).")
    print("PASS HG23a: exact Q torsion C3^2 and -3 twist torsion C3.")
    print("PASS HG23a: the nonzero point class at T=1 is three-divisible,")
    print("      hence nontorsion; the rational Mordell-Weil rank is positive.")
    print("PASS HG23b ingredients: direct disjoint-divisor Weil pairings are1;")
    print("      all other quadratic twists have zero rational three-torsion.")


def fixed_ell_conics():
    data = seed_chart()
    Z = PowerSeriesRing(QQ, "z", default_prec=2)
    z = Z.gen()
    RX = PolynomialRing(Z, "x")
    x = RX.gen()
    maps = []
    for ell, r, k in data:
        cols = []
        for j in range(6):
            rr, kk = RX(r), RX(k)
            if j < 4:
                rr += z*x**j
            else:
                kk += z*x**(j-4)
            ff, _, _, _ = hermite_row(RX(ell), rr, kk)
            cols.append(vector(QQ, [ff[a][1] for a in range(8)]))
        maps.append(matrix(cols).transpose())
    zero = zero_matrix(QQ, 8, 6)
    M = block_matrix([[maps[0], -maps[1], zero],
                      [maps[0], zero, -maps[2]]])
    assert M.rank() == 16
    K = M.right_kernel().basis_matrix()
    assert K.nrows() == 2 and K[:, :2].is_one()
    pivots = M.pivots()
    inverse = M.matrix_from_columns(pivots).inverse()
    P = PolynomialRing(QQ, names=("u", "A", "B"))
    u, A, B = P.gens()
    S = PowerSeriesRing(P, "s", default_prec=4)
    s = S.gen()
    R = PolynomialRing(S, "x")
    x = R.gen()

    def matching(v, w=None):
        rows = []
        for i, (ell, r, k) in enumerate(data):
            rr = R(r)+s*sum(S(v[6*i+j])*x**j for j in range(4))
            kk = R(k)+s*sum(S(v[6*i+4+j])*x**j for j in range(2))
            if w is not None:
                rr += s*s*sum(S(w[6*i+j])*x**j for j in range(4))
                kk += s*s*sum(S(w[6*i+4+j])*x**j for j in range(2))
            ff, _, _, _ = hermite_row(R(ell), rr, kk)
            rows.append(ff)
        return [rows[0][j]-rows[i][j] for i in (1, 2) for j in range(8)]

    def third(v):
        quadratic = vector(P, [a[2] for a in matching(v)])
        w0 = vector(P, 18)
        values = -inverse*quadratic
        for j, p in enumerate(pivots):
            w0[p] = values[j]
        assert M*w0 == -quadratic
        w = w0+A*vector(P, K[0])+B*vector(P, K[1])
        matched = matching(v, w)
        assert all(not a[1] and not a[2] for a in matched)
        cubics = [a[3] for a in matched]
        assert all(a.degree(A) <= 1 and a.degree(B) <= 1
                   and not a.coefficient({A: 1, B: 1}) for a in cubics)
        return matrix(P, [[a.derivative(A), a.derivative(B), a(A=0, B=0)]
                          for a in cubics])

    finite = third(vector(P, K[0])+u*vector(P, K[1]))
    U = PolynomialRing(QQ, "u")
    minors = []
    for indices in combinations(range(16), 3):
        minor = U(finite.matrix_from_rows(indices).det())
        if minor:
            minors.append(minor)
            if len(minors) == 2:
                break
    assert len(minors) == 2
    gg, bezout1, bezout2 = minors[0].xgcd(minors[1])
    assert gg == 1 and bezout1*minors[0]+bezout2*minors[1] == 1
    infinite = matrix(QQ, [[QQ(a) for a in row]
                           for row in third(vector(P, K[1]))])
    assert infinite[:, :2].rank() == 2 and infinite.rank() == 3
    print("PASS HG23c: no affine lines or geometrically integral plane conics")
    print("      through the HG18 seed with all three ell polynomials fixed.")


def two_norm_reduction():
    P = PolynomialRing(QQ, names=("a", "v", "D", "E", "w"))
    a, v, D, E, w = P.gens()
    K = P.fraction_field()
    R = PolynomialRing(K, "t")
    t = R.gen()
    d = (a*v+3*v*v+2*a+6*v+3)/(v-1)
    q1 = t**3+a*t*t+(1-v*v-d)*t-1
    q2 = t**3+d*t*t+(a+d)*t-v*v
    H = (v*v+v+1)/(v+1)*(t*t+t+1)
    gp, rem = (q1*q1+q1*q2+q2*q2).quo_rem(H)
    assert not rem
    gm = H*(q2-q1)
    g1, g2 = (gp+gm)/2, (gp-gm)/2
    N = g1*g1+q1**3
    assert N == g2*g2+q2**3 and not N[0] and not N[1]
    f = N//(t*t)
    assert f.degree() == 7 and f.is_monic()
    assert q1(t=0) == -1 and q2(t=0) == -v*v
    assert g1(t=0) == 1 and g2(t=0) == v**3
    A = (N[8]-D*D)/3
    B = (N[7]-3*A*A-2*D*E)/3
    L = N[2]/(2*w**3)+3*B*B/(8*w)-3*A*w/2
    q = t**3+A*t*t+B*t-w*w
    g = D*t**4+E*t**3+L*t*t-3*B*w/2*t+w**3
    residual = g*g+q**3-N
    assert all(not residual[j] for j in (0, 1, 2, 7, 8, 9))
    equations = [
        2*E*w**3-3*B*w*L+B**3-6*A*B*w*w+3*w**4-N[3],
        L*L-3*B*w*E+2*D*w**3+3*A*B*B-3*A*A*w*w-6*B*w*w-N[4],
        2*E*L-3*B*w*D+3*A*A*B+3*B*B-6*A*w*w-N[5],
        E*E+2*D*L+A**3+6*A*B-3*w*w-N[6]]
    assert [residual[j] for j in range(3, 7)] == equations
    # Positive controls at the exact HG11 seed a=-9,v=2. Substitution
    # into the entire rational-function coefficient field is unnecessary.
    seed = {a: QQ(-9), v: QQ(2), D: QQ(0), E: QQ(0), w: QQ(1)}
    for oldq, oldg, oldw in ((q1, g1, K(1)), (q2, g2, K(v))):
        sub = dict(seed)
        sub.update({D: QQ(oldg[4].subs(seed)),
                    E: QQ(oldg[3].subs(seed)), w: QQ(oldw.subs(seed))})
        assert all(not eq.subs(sub) for eq in equations)
        assert A.subs(sub) == oldq[2].subs(seed)
        assert B.subs(sub) == oldq[1].subs(seed)
        assert L.subs(sub) == oldg[2].subs(seed)
    print("PASS HG23e: four explicit remaining rational equations in a,v,D,E,w;")
    print("      no independent third global class or dimension claim is inferred.")


def characteristic_two_control():
    E = EllipticCurve(GF(2), [0, 0, 1, 0, 0])
    assert E.cardinality() == 3 and E.change_ring(GF(4, "z")).cardinality() == 9
    assert all(5+4*g > 10 for g in (2, 3))
    print("PASS HG23d positive control: genus1 allows maximal three-rank at2;")
    print("      the general genus>=2 obstruction is a written Weil-bound proof.")


if __name__ == "__main__":
    node_arithmetic()
    fixed_ell_conics()
    two_norm_reduction()
    characteristic_two_control()
    print("HG23 exact checks passed. Global simple exact C3^3 over Q remains open.")
