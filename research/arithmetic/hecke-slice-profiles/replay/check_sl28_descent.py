"""sage -python check_sl28_descent.py (SageMath 10.9, assertions enabled).

See HECKE_DESCENT_CORRECTION.md. Inputs from the LMFDB 9T27 list.
The nonics are controls for ordinary descent. The cyclic septic field
is the input for the upper triangular realization.
"""
from itertools import product

from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, pari

# p, nonic in ascending powers, residue degrees at 2, order of D_p
CASES = (
    (1429, [-1, -1, -7, -1, -12, 0, -4, 1, 0, 1], [1, 1, 7], 4),
    (1567, [-4, 20, -45, 52, -40, 34, -25, 10, -2, 1], [1, 1, 7], 4),
    (1613, [1, -1, 12, 12, -12, -8, 6, 0, -2, 1], [9], 4),
    (1693, [-14, 5, 19, -8, 24, 85, -2, -18, 0, 1], [1, 1, 7], 2),
    (1997, [-4, 16, -25, 23, -18, 5, 4, 0, -3, 1], [1, 1, 7], 2),
)


def controls():
    R = PolynomialRing(QQ, "x")
    for p, coeffs, at_two, order in CASES:
        f = R(coeffs)
        assert ZZ(p).is_prime() and f.degree() == 9 and f.is_irreducible()
        K = pari(f).nfinit()
        assert K.nf_get_sign() == [1, 4] and pari(f).nfdisc() == p**4
        assert pari(f).polgalois()[:3] == [504, 1, 27]  # 9T27
        assert sorted(int(P[3]) for P in K.idealprimedec(2)) == at_two
        decomposition = sorted((int(P[2]), int(P[3])) for P in K.idealprimedec(p))
        assert decomposition == [(1, 1)] + [(2, order//2)]*(8//order)
        # Signature (1,4) means nontrivial complex conjugation.
        F = GF(8, "a", modulus=[1, 1, 0, 1])
        possible = [b for b in F if (b in (0, 1)) == (order == 2)]
        assert all((b*b + b) + F(1 + (p-1)//2) != 0 for b in possible)
        print(p, at_two, decomposition, "epsilon=0 by",
              "Frobenius sum" if order == 4 else "parity")


def identities():
    F = GF(8, "a", modulus=[1, 1, 0, 1])
    a = F.gen()
    units = [z for z in F if z]
    assert a**3 == a+1
    for s in units:
        # The local binary cup has a zero factor at each ramified place.
        assert not (s.trace() and (a/s + a*a*s).trace())
        # Square of an involutive lift and its commutation condition.
        assert [y for y in F if s**2*y+s == 0] == [1/s]
        for t in F:
            possible = [y for y in F if s**2*y == t**2/s]
            assert len(possible) == 1
            y = possible[0]
            ratio = t/s
            assert s*y + t/s == ratio**2 + ratio
            # A commuting lift of Frobenius can have order four.
            assert (t*t*y+t == 0) == (t in (0, s))
            assert (ratio**2 + ratio).trace() == 0
            assert (ratio**2 + ratio == 0) == (t in (0, s))
    for x, u, v in product(F, repeat=3):
        value = sum(z*(x/z).trace()*(a*z*v + a*a*u/z).trace() for z in units)
        assert value == a*(x*x*v + (x*u)**4)
    print("7 local trace identities, 512 binary-cup expansions")


def dual_test():
    """Squarefree test (8), including the order-four Frobenius case."""
    F = GF(8, "a", modulus=[1, 1, 0, 1])
    a = F.gen()
    units = [z for z in F if z]
    for x, v in product(F, repeat=2):
        for j in (1, 3):
            assert sum(z**j * (x/z).trace() * (z*v).trace()
                       for z in units) == x**(1+j)*v

    # Old binary norm fails locally for b=a, s=a^2.
    s = a*a
    assert not s.trace() and (s*a).trace() and (a/s + a*a*s).trace()
    for b, c in product(F, (0, 1)):
        total = F.zero()
        for s in units:
            r, t = 1/s, b*b/s
            total += s*((F(c)+b)*r.trace() + t.trace())
            for y in (r, t):
                assert sum((z*y).trace()/z for z in units) == y
            # The central local cup cancels, including under transport.
            assert s*s*((F(c)+b*b)*r+t) + s**8*F(c) == 0
        assert total == F(c)+b*b+b

    # Check d(9) as a polynomial, with the two factors multiplied
    # according to (2), the crossed-homomorphism law and dL3.
    R = PolynomialRing(F, names="x,y,A,l,t,v,B,m,d,e,f")
    x, y, A, l, t, v, B, m, d, e, f = R.gens()
    def cup(x, y, A, d, e, f):
        return A*e + y*(d+x**2*e) + x**4*f
    boundary = (cup(t, v, B, d, e, f)
                + cup(x+t, y+v, A+B+x**2*v+(x*t)**4, d, e, f)
                + cup(x, y, A, l+d+t**2*e, m+e, t**4*e)
                + cup(x, y, A, l, m, f))
    # Only the sum of the last two L3 inputs matters, namely L3(i)+x(h)^4 ell(i).
    assert boundary == 0
    print("128 torus projections, 16 local sums, old-norm obstruction, cocycle (9)")


def borel():
    """An arithmetic realization for the order-56 upper triangular subgroup."""
    R = PolynomialRing(QQ, "x")
    x = R.gen()
    P = x**7 + x**6 - 270*x**5 + 116*x**4 + 19848*x**3 - 31904*x**2 - 375552*x + 720896
    assert ZZ(631).is_prime() and P.is_irreducible()
    assert pari.polsubcyclo(631, 7)[0] == pari(P)
    assert len(pari(P).polrootspadic(2, 24)) == 7
    assert len(P.real_roots()) == 7 and min(P.real_roots()) > -22
    B = pari(P).bnfinit(1)
    # The certified quotient of the trivial group has to be trivial.
    assert B.bnf_get_no() == 1 and B.bnfcertify(1) == 1
    units = list(B.bnf_get_fu())
    assert len(units) == 6
    assert all(abs(u.norm()) == 1 and B.nfalgtobasis(u).denominator() == 1
               for u in units)
    units = [R(str(u.lift())) for u in units]
    conj = [R(str(t)) for t in B.nfgaloisconj()]
    assert len(set(conj)) == 7 and all(P(t) % P == 0 for t in conj)
    pi = 63321 + 8*x
    primes = [ZZ(4409), ZZ(925630189617460587146472699049)]
    assert abs(P.resultant(pi)) == primes[0]*primes[1]
    for p in primes:
        assert p.is_prime() and p % 8 == 1 and P.discriminant() % p
        roots = P.change_ring(GF(p)).roots(multiplicities=False)
        assert len(roots) == 7
        chars = matrix(GF(2), [[int(not u.change_ring(GF(p))(t).is_square()) for u in units]
                               for t in roots])
        assert chars.rank() == 6
        for t in roots:
            vals = [pi(z).change_ring(GF(p))(t) for z in conj]
            assert len(set(vals)) == 7 and vals.count(0) == 1
            assert all(not w.is_square() for w in vals if w)
        print("Borel", p, "seven simple roots, six nonsquares per row, unit rank six")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    identities()
    dual_test()
    controls()
    borel()
