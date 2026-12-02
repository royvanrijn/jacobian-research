"""Focused internal audit of ramified divisors and root-of-unity exclusions."""
from sage.all import (QQ, PolynomialRing, FunctionField, CyclotomicField,
                      euler_phi)

R = PolynomialRing(QQ, "x")
x = R.gen()
U = 1372*x*x-2005*x-20
V = 1372*x*x+659*x-2
H = -444528*x*x+909144*x-810
K = -455504*x*x+488*x-2
F = x*x*H*H-x*U**3
assert F == (x-2)**2*K*K-(x-2)*V**3
base = FunctionField(QQ, "x")
xx = base.gen()
S = PolynomialRing(base, "y")
L = base.extension(S.gen()**2-base(F(xx)), "y")
y, xx = L.gen(), L(xx)
O = L.maximal_order()
infinities = L.places_infinite()
assert len(infinities) == 1 and infinities[0].degree() == 1
inf = infinities[0]
assert xx.valuation(inf) == -2 and y.valuation(inf) == -7
for a, B, Q in [(0, H, U), (2, K, V)]:
    Wa = O.ideal(xx-a, y).place()
    Qplace = O.ideal(L(Q(xx)), y+(xx-a)*L(B(xx))).place()
    f = (xx-a)**2*L(B(xx))+(xx-a)*y
    assert Wa.degree() == 1 and Qplace.degree() == 2
    assert (xx-a).valuation(Wa) == 2 and y.valuation(Wa) == 1
    assert f.valuation(Wa) == 3 and f.valuation(Qplace) == 3
    assert f.valuation(inf) == -9
    assert f.divisor() == 3*(Wa.divisor()+Qplace.divisor()-3*inf.divisor())
    print("mark", a, ": ord_branch=3, closed quadratic order=3, pole_infinity=9; exact divisor verified")

P = x**6+x**5+6*x**4+58*x**3+66*x*x+121*x+1331
assert P.is_irreducible()
orders = [m for m in range(2, 2593) if euler_phi(m) <= 36]
assert len(orders) == 71
for m in orders:
    E = CyclotomicField(m)
    T = PolynomialRing(E, "t")
    t = T.gen()
    p = T(P.list())
    assert p.gcd(p(E.gen()*t)).degree() == 0
print("Alternate cyclotomic-field gcd implementation excludes all 71 orders")
# A root-of-unity-ratio control must be detected by the same gcd criterion.
E = CyclotomicField(3)
T = PolynomialRing(E, "t")
t = T.gen()
bad = t**6+58*t**3+1331
assert bad.gcd(bad(E.gen()*t)).degree() == 6
print("Root-of-unity-ratio negative control detected")
