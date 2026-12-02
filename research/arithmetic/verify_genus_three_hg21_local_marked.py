"""HG22: exact marked local-solvability certificates at 5,13,17.

Run with SageMath 10.9:
    sage -python research/arithmetic/verify_genus_three_hg21_local_marked.py

The five-adic proof uses exact rational Hensel centers, inverse-Jacobian
valuations and exact Laurent polynomials. No p-adic approximation, torsion
projection search, or presumed rational reconstruction is a proof input.
The written note supplies the Hensel and intersection-theoretic arguments.
"""
from hashlib import sha256
import json
from pathlib import Path
from sage.all import (QQ, ZZ, GF, PolynomialRing, LaurentPolynomialRing,
                      HyperellipticCurve, inverse_mod, matrix, prod, vector)

HERE = Path(__file__).resolve().parent
INPUT = HERE/"genus_three_hg21_local_marked_certificate.json"
assert sha256(INPUT.read_bytes()).hexdigest() == (
    "c6fd38cabb4f1f7c513cc3773603c540df19192f3632b66a7ebe0dc1451a489b")
DATA = json.loads(INPUT.read_text())
assert DATA["format_version"] == 1

R = PolynomialRing(QQ, "x")
x = R.gen()
FSTAR = prod((x-i)**2-5**(3*(i+1)) for i in range(4))
B = (x**8+QQ(4345)/1944*x**7+QQ(414001)/186624*x**6
     +QQ(1294139)/1119744*x**5+QQ(57295063)/161243136*x**4
     +QQ(40353607)/483729408*x**3
     +QQ(13841287201)/557256278016*x*x
     +QQ(13841287201)/5015306502144*x)
H = (x**8+17089843738*x**7+124265609308*x**6+96695470106*x**5
     -95744725807*x**4-1436544632*x**3-83441992839*x*x
     +122197282125*x+127999995500)
M0 = ZZ(5)**13*13*17


def decode(alpha):
    ell = x*x+alpha[1]*x+alpha[0]
    g = x**6+sum(alpha[2+j]*x**j for j in range(6))
    q = alpha[10]*x**3+x*x+alpha[9]*x+alpha[8]
    return ell, g, q, alpha[11]


def auxiliary_jacobian(f, ell, g, q, c):
    t = f.parent().gen()
    derivatives = ([-2*f*ell, -2*f*ell*t]
                   + [2*g*t**j for j in range(6)]
                   + [-3*c*q*q*t**j for j in (0, 1, 3)] + [-q**3])
    return matrix(f.base_ring(), [
        [d[j] for j in range(12)] for d in derivatives]).transpose()


def vertical_values(alpha, precision=16):
    """Gauss valuations on the four components adjacent to infinity_plus.

    All coefficient computations are exact over QQ and Z/(5^precision).
    A square-root series through z^(precision-1) has a proved error bound
    on each annulus. It is not a floating-point root approximation.
    """
    ell, g, _, _ = decode(alpha)
    m = ZZ(5)**precision
    S = PolynomialRing(ZZ, "z")
    z = S.gen()
    L = LaurentPolynomialRing(QQ, "U")
    U = L.gen()
    answer = []
    for i, thickness in enumerate((3, 6, 9, 12)):
        hi = prod((z+i-j)**2-5**(3*(j+1))
                  for j in range(4) if j != i)
        root = ZZ(prod(i-j for j in range(4) if j != i)) % 5
        # Integral Newton lifting, with an explicitly verified final residue.
        for _ in range(precision.bit_length()):
            root = (root-(root*root-hi[0])*inverse_mod(2*root, m)) % m
        assert (root*root-hi[0]) % m == 0
        coefficients = [root]
        inverse = inverse_mod(2*root, m)
        for j in range(1, precision):
            coefficients.append(
                ((hi[j]-sum(coefficients[k]*coefficients[j-k]
                            for k in range(1,j)))*inverse) % m)
        approx = S(coefficients)
        assert all((approx*approx-hi)[j] % m == 0
                   for j in range(precision))
        u = QQ(5)**(thickness-1)*U
        v = -QQ(5)/U
        zz = (v-u)/2
        square_root = sum(QQ(a)*zz**j for j,a in enumerate(coefficients))
        xx = L(i)+zz
        value = g(xx)+ell(xx)*square_root*(u+v)/2
        val = min(a.valuation(5) for a in value.coefficients())
        assert val < precision
        answer.append(ZZ(val))
    return answer


def five_certificates():
    verticals = []
    det_vals, inverse_vals, corrections = [], [], []
    uniform_radius = []
    for record in DATA["five_rows"]:
        alpha = vector(QQ, [ZZ(s) for s in record["center"]])
        assert len(alpha) == 12 and all(a.denominator() == 1 for a in alpha)
        ell, g, q, c = decode(alpha)
        residual = g*g-FSTAR*ell*ell-c*q**3
        values = vector(QQ, [residual[j] for j in range(12)])
        J = auxiliary_jacobian(FSTAR, ell, g, q, c)
        inverse = J.inverse()
        t = max(0, -min(a.valuation(5) for a in inverse.list()))
        n = min(a.valuation(5) for a in inverse*values)
        assert (t,n) == (record["t"], record["n"])
        assert n >= t+2
        nf = min(n, 46-t)
        assert nf >= t+2
        invariants = {
            "c": c.valuation(5), "q3": q[3].valuation(5),
            "gell": g.resultant(ell).valuation(5),
            "gq": g.resultant(q).valuation(5),
            "ellq": ell.resultant(q).valuation(5),
            "discq": q.discriminant().valuation(5)}
        assert invariants == record["invariants"]
        assert max(invariants.values()) < nf
        vv = vertical_values(alpha)
        assert vv == record["verticals"] and max(vv) < min(16,nf)
        verticals.append(vv)
        det_vals.append(J.det().valuation(5))
        inverse_vals.append(t)
        corrections.append(n)
        uniform_radius.append(nf)
    assert det_vals == [13,10,52]
    assert inverse_vals == [6,6,22]
    assert corrections == [29,30,29]
    assert uniform_radius == [29,30,24]
    V = matrix(GF(3), verticals)
    assert V[:,:3].det() == 2 and V.rank() == 3
    assert all(sum(row) == 0 for row in V)
    # Check compatibility with the kernel of the full regular-graph
    # Laplacian: modulo3, values progress linearly along every chain.
    edges = []
    internal = []
    next_vertex = 2
    for length in (3,6,9,12):
        chain = [0]+list(range(next_vertex,next_vertex+length-1))+[1]
        next_vertex += length-1
        internal.append(chain[1:-1])
        edges += list(zip(chain,chain[1:]))
    lap = matrix(ZZ, next_vertex, next_vertex)
    for a,b in edges:
        lap[a,a] += 1
        lap[b,b] += 1
        lap[a,b] -= 1
        lap[b,a] -= 1
    assert next_vertex == 28
    for row in V:
        phi = vector(GF(3),28)
        for i,chain in enumerate(internal):
            for distance,vertex in enumerate(chain,1):
                phi[vertex] = distance*row[i]
        assert lap.change_ring(GF(3))*phi == 0
    print("PASS p5: inverse valuations",inverse_vals,
          "; Newton correction valuations",corrections)
    print("PASS p5: uniform f=Fstar mod5^46 correction bounds",uniform_radius)
    print("PASS p5: coprime charts and vertical matrix",verticals,
          "; first-three determinant2 modulo3.")


def good_prime_certificates():
    # Odd model with its rational branch point at infinity. Its conversion
    # is exact and the y-scaling is an explicitly verified rational square.
    F = sum(B[j]*(x-1)**(8-j) for j in range(9))
    F = F.monic()
    sQQ = QQ(663552)/117649/(QQ(8)/27)
    assert F.degree() == 7 and F(1) == sQQ**2
    for p in (13,17):
        k = GF(p)
        S = PolynomialRing(k,"T")
        T = S.gen()
        ff = S(F.list())
        bb = S(B.list())
        s = k(sQQ)
        J = HyperellipticCurve(ff).jacobian()(k)
        base = J([T-1,s])
        classes, rows, determinants = [], [], []
        for record in DATA["good_prime_rows"][str(p)]:
            ell,g,q = [S(record[name]) for name in ("ell","g","q")]
            c = k(record["c"])
            assert g.is_monic() and ell.is_monic() and q[2] == 1
            assert g.degree() == 6 and ell.degree() == 2 and q.degree() == 3 and c
            assert g*g-bb*ell*ell == c*q**3
            assert g.gcd(ell*q) == ell.gcd(q) == 1
            determinant = auxiliary_jacobian(bb,ell,g,q,c).det()
            assert determinant == k(record["det"]) and determinant
            rr = (g*q.inverse_mod(ell**2)) % (ell**2)
            kk = (g-(rr**3 % (ell**2))/c) // (ell**2)
            assert rr == S(record["r"]) and kk == S(record["k"])
            assert (rr*rr % (ell**2))/c == q
            a = sum(q[j]*(T-1)**(3-j) for j in range(4)).monic()
            inverse = (T-1).inverse_mod(a)
            b = (-s*(T-1)**4*g(inverse)
                 *ell(inverse).inverse_mod(a)) % a
            assert (b*b-ff) % a == 0
            point = J([a,b])-base
            assert 3*point == J(0)
            classes.append(point)
            rows.append((ell,g,q,c))
            determinants.append(int(determinant))
        span = [a*classes[0]+b*classes[1]+c*classes[2]
                for a in range(3) for b in range(3) for c in range(3)]
        assert len({(tuple(P[0].list()),tuple(P[1].list())) for P in span}) == 27
        # Weil pairing with the shared pole divisor 2infinity_plus+
        # infinity_minus. The common-support tame-symbol sign is -1.
        for i in range(3):
            for j in range(i+1,3):
                li,gi,qi,ci = rows[i]
                lj,gj,qj,cj = rows[j]
                assert qi.gcd(qj) == 1
                vi = (-gi*li.inverse_mod(qi)) % qi
                vj = (-gj*lj.inverse_mod(qj)) % qj
                left = qj.monic().resultant((gi+li*vj) % qj)
                right = qi.monic().resultant((gj+lj*vi) % qi)
                pairing = -left/right*cj*qj[3]**3/(ci*qi[3]**3)
                assert pairing == 1
        print("PASS p"+str(p)+": three independent isotropic rows; determinants",
              determinants,"and span27.")


def refined_coefficient_region():
    m = ZZ(5)**33
    residues = []
    for j in range(8):
        delta = FSTAR[j]-H[j]
        assert delta.denominator() == 1 and ZZ(delta) % (5**13) == 0
        residues.append((ZZ(delta)//(5**13)*inverse_mod(221,m)) % m)
    Hnew = H+M0*R(residues)
    assert all(ZZ(a) % (5**46) == 0 for a in Hnew-FSTAR)
    assert all(ZZ(a) % M0 == 0 for a in Hnew-H)
    for p in (13,17):
        assert Hnew.change_ring(GF(p)) == B.change_ring(GF(p))
    print("PASS: explicit nonempty HG21 subfamily with modulus5^46*13*17.")


if __name__ == "__main__":
    five_certificates()
    good_prime_certificates()
    refined_coefficient_region()
    print("HG22 exact checks passed. Global rational marked nonemptiness remains open.")
