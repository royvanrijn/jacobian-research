"""Exact certificates for a geometrically simple genus-three [6,6] example.

Run with SageMath 10.9 from the repository root:
    sage -python research/arithmetic/verify_genus_three_simple_six_six_torsion.py

All arithmetic is exact. This is an internal computational certificate,
not an independent replay, external review, or formal verification.
"""
from sage.all import (QQ, ZZ, GF, PolynomialRing, HyperellipticCurve,
                      binomial, cyclotomic_polynomial, euler_phi, gcd, lcm)

R = PolynomialRing(QQ, "x")
x = R.gen()
U = 1372*x*x-2005*x-20
V = 1372*x*x+659*x-2
H = -444528*x*x+909144*x-810
K = -455504*x*x+488*x-2
F = x*x*H*H-x*U**3
assert F == (x-2)**2*K*K-(x-2)*V**3
assert F == (-2582630848*x**7+208927682544*x**6-824713407924*x**5
             +834992995021*x**4-1233258180*x**3+3062100*x*x+8000*x)
assert F.degree() == 7 and F.is_squarefree()
Q, remainder = F.quo_rem(x*(x-2))
assert not remainder and Q.degree() == 5 and Q.is_irreducible()
assert U.is_squarefree() and V.is_squarefree()
assert gcd(U, x*(x-2)*H) == gcd(V, x*(x-2)*K) == 1
assert H(0) and K(2) and U(0) and V(2)

q1, q2 = x*U, (x-2)*V
g1, g2 = x*x*H, (x-2)**2*K
assert g1*g1-F*x*x == q1**3
assert g2*g2-F*(x-2)**2 == q2**3
marks = [(q1.monic(), (-x*H) % q1),
         (q2.monic(), (-(x-2)*K) % q2)]
C = HyperellipticCurve(F)
J = C.jacobian()(QQ)
Ds = [J([q, v]) for q, v in marks]
assert all(3*D == J(0) for D in Ds)
print("Exact QQ Cantor replay: both marked classes killed by 3")

expected = {
    11: x**6+x**5+6*x**4+58*x**3+66*x*x+121*x+1331,
    19: x**6+9*x**4+88*x**3+171*x*x+6859,
    43: x**6+3*x**5-6*x**4+202*x**3-258*x*x+5547*x+79507,
}
orders = []
for p, P in expected.items():
    fp = F.change_ring(GF(p))
    assert fp.degree() == 7 and fp.is_squarefree()
    Cp = HyperellipticCurve(fp)
    assert R(Cp.frobenius_polynomial().list()) == P
    # Direct extension-field point counts also reconstruct the polynomial;
    # this does not rely on Sage's Frobenius-polynomial implementation.
    counts = []
    for n in (1, 2, 3):
        field = GF(p**n, name="b")
        fpn = F.change_ring(field)
        counts.append(1+sum(1 if not fpn(a) else
                            (2 if fpn(a).is_square() else 0) for a in field))
    sums = [0]+[p**n+1-counts[n-1] for n in (1, 2, 3)]
    cc = [QQ(1)]
    for n in (1, 2, 3):
        cc.append(-sum(cc[n-i]*sums[i] for i in range(1, n+1))/n)
    direct = (x**6+cc[1]*x**5+cc[2]*x**4+cc[3]*x**3
              +p*cc[2]*x*x+p*p*cc[1]*x+p**3)
    assert direct == P
    Jp = Cp.jacobian()(GF(p))
    ds = [Jp([q.change_ring(GF(p)), v.change_ring(GF(p))])
          for q, v in marks]
    span = []
    for a in range(3):
        for b in range(3):
            D = a*ds[0]+b*ds[1]
            assert D not in span
            span.append(D)
    assert all(3*D == Jp(0) for D in span)
    if p == 11:
        W0 = Jp([x.change_ring(GF(p)), R(0).change_ring(GF(p))])
        W2 = Jp([(x-2).change_ring(GF(p)), R(0).change_ring(GF(p))])
        assert 2*W0 == 2*W2 == Jp(0)
        full = []
        for D in span:
            for a in range(2):
                for b in range(2):
                    E = D+a*W0+b*W2
                    assert E not in full
                    full.append(E)
        assert len(full) == 36
    orders.append(ZZ(P(1)))
    print(f"p={p}: counts {counts}, #J={P(1)}, marked span {len(span)}")
assert orders == [1584, 7128, 84996] and gcd(orders) == 36
print("Full rational torsion: two branch classes and marked 3-rank two; bound 36")

# Exclude every root-of-unity quotient of distinct roots of P_11.
P = expected[11]
assert P.is_irreducible()
Z = PolynomialRing(QQ, "z")
z = Z.gen()
RX = PolynomialRing(Z, "X")
X = RX.gen()
pp = RX(P.list())
residual, remainder = Z(pp.resultant(pp(X*z))).quo_rem((z-1)**6)
assert not remainder and residual(1)
tested = []
for m in range(2, 2593):
    if euler_phi(m) <= 36:
        assert residual % Z(cyclotomic_polynomial(m))
        tested.append(m)
assert len(tested) == 71
print("Absolute simplicity: irreducible P_11; all 71 possible cyclotomic orders excluded")

# The rational Padé family producing the example. Denominators in this
# construction are units at s=-3 modulo 11,19,43.
A = PolynomialRing(QQ, "s")
s = A.gen()
field = A.fraction_field()
T = PolynomialRing(field, "t")
t = T.gen()
delta = (s-1)*(s+1)*(s*s+s+1)**3
u = field(-4*s**6-4*s**5+5*s**3+10*s*s+6*s+2)/delta
v = field(-s**3-5*s*s-3*s-1)/delta
w = field(-3*s**5+4*s**3+6*s*s+6*s+2)/delta
zeta = field(-s*s-3*s-1)/delta
Uf, Vf = t*t+u*t+v, t*t+w*t+zeta
a = field(1)/(1-s**3)
raw = t*Uf**3-(t-1)*Vf**3
B, remainder = raw.quo_rem((t-a)**3)
assert not remainder and B.degree() == 3
L = zeta
kap = zeta*zeta/a**3
P3, Q3 = kap*(t-a)**3, -L/kap*B
hf, remainder = (P3+Q3).quo_rem(2*t)
assert not remainder and hf.degree() == 2
kf, remainder = (Q3-P3).quo_rem(2*(t-1))
assert not remainder and kf.degree() == 2
ff = t*t*hf*hf+L*t*Uf**3
assert ff == (t-1)**2*kf*kf+L*(t-1)*Vf**3
assert ff.degree() == 7 and ff(0) == ff(1) == 0


def at(poly, value):
    return R([c.numerator()(value)/c.denominator()(value) for c in poly])


assert 30118144**2*at(ff, -3)(x/2) == F
for p in expected:
    for poly in (ff, hf, kf, Uf, Vf):
        for c in poly:
            num, den = c.numerator(), c.denominator()
            common = lcm([d.denominator() for d in list(num)+list(den)])
            nums = [ZZ(common*d) for d in list(num)+list(den)]
            content = gcd(nums)
            integral_den = common*den/content
            assert all(d.denominator() == 1 for d in integral_den)
            assert integral_den(-3) % p
# At 19 the squarefree-support and branch-point controls needed in the
# written family divisor proof remain nondegenerate. At 11, U happens to
# have a double root, so squarefreeness must not be inferred there.
uf19, vf19, hf19, kf19 = [at(poly, -3).change_ring(GF(19))
                          for poly in (Uf, Vf, hf, kf)]
xp19 = uf19.parent().gen()
assert uf19.is_squarefree() and vf19.is_squarefree()
assert gcd(uf19, xp19*(xp19-1)*hf19) == 1
assert gcd(vf19, xp19*(xp19-1)*kf19) == 1
assert hf19(0) and kf19(1) and uf19(0) and vf19(1)
print("Rational one-parameter family: exact identities and integral specialization checked")


def transvectant(left, right, order, xx, zz):
    def diff(poly, variable, n):
        for _ in range(n):
            poly = poly.derivative(variable)
        return poly
    return sum((-1)**i*binomial(order, i)
               *diff(diff(left, xx, order-i), zz, i)
               *diff(diff(right, xx, i), zz, order-i)
               for i in range(order+1))


def invariant(poly):
    B = PolynomialRing(QQ, names=("X", "Z"))
    xx, zz = B.gens()
    octic = sum(c*xx**i*zz**(8-i) for i, c in enumerate(poly))
    j2 = QQ(transvectant(octic, octic, 8, xx, zz))
    cov = transvectant(octic, octic, 4, xx, zz)
    j4 = QQ(transvectant(cov, cov, 8, xx, zz))
    assert j2
    return j4/j2**2


assert invariant(at(ff, -3)) != invariant(at(ff, 4))
assert 11*19*43 == 8987
print("Geometric invariant J4/J2^2 differs at s=-3 and s=4; CRT modulus 8987")
print("PASS: simple exact [6,6] witness and nonconstant rational family certificates")
