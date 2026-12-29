"""Exact LT16 certificates. Run with SageMath 10.9 (sage -python)."""
from math import gcd

from sage.all import GF, QQ, Zmod, PolynomialRing, matrix


def models(z):
    return z*(z+15)*(z-13), (z-48)*(z**2+51*z+2304), z*(z-120)*(z+8)


def check_model():
    z = PolynomialRing(QQ, 'z').gen()
    R, g, _ = models(z)
    x = 84/(27-z)-1
    H = (x**2-1)*(x**2-25)*(5*x**2+3)
    A = -(9*x-19)*(x+1)
    B = -(x-1)*(x-5)
    assert (R*g).is_squarefree()
    assert A == -2352*z/(27-z)**2
    assert (42/(x+1)**2)**2*A*B == R
    assert H*B == 387072*g*((z+15)*(z-13)/(27-z)**4)**2


def trace(F, p):
    """Prime-field trace for the cubic with one point at infinity."""
    assert F.degree() == 3 and F.is_squarefree()
    return -sum(0 if not F(i) else 1 if F(i).is_square() else -1 for i in range(p))


def check_lines():
    R, _, _ = models(PolynomialRing(GF(17), 'z').gen())
    assert trace(R, 17) == -6
    k = GF(31)
    assert not k(36-4*17).is_square()
    ring = Zmod(31**2)
    s = PolynomialRing(ring, 'X').gen()
    q = s**2+6*s+17
    assert (s**16 % q)[1] % 31
    assert s**32 % q == 389+682*s
    assert 682 % 31 == 0 and 682 % 31**2 and 389 % 31
    print('Frobenius at 17: X^32 = 389 + 682 X mod (X^2 + 6X + 17, 961)')


def obstruction(R, g, p):
    """Eliminate B using the order-p zero at -P. U is z(P)^p."""
    k = R.base_ring()
    D = PolynomialRing(k, 'U')
    U = D.gen()
    h = (p-1)//2
    r, t = R**h, g**h
    a, b = h+3, h+1
    # The columns record R^h z^j mod (z^p-U).
    L = matrix(D, p, a)
    for j in range(a):
        for i, c in enumerate(r.list()):
            power, row = divmod(i+j, p)
            L[row, j] += c*U**power
    # A and B have degree at most a-1 and b-1. Retain two necessary
    # even equations and the one odd equation. No converse is needed.
    f = r*t
    even = matrix(D, 2, a, lambda i, j: f[(i+2)*p-1-j])
    odd = matrix(D, 1, b, lambda i, j: t[p-1-j])
    W = L[b:].stack(even).stack(odd*L[:b])
    assert W.dimensions() == (a, a)
    return W.det()


def check_prime(p):
    z = PolynomialRing(GF(p), 'z').gen()
    R, g, E = models(z)
    assert (R*g).is_squarefree() and 387072 % p
    h = (p-1)//2
    assert trace(E, p) == 0 and (E**h)[p-1] == 0
    assert trace(R, p) == {23: 0, 31: -4}[p]
    det = obstruction(R, g, p)
    U = det.parent().gen()
    if p == 23:
        quartic = U**4+17*U**3+20*U**2+15*U+5
        assert quartic.is_irreducible()
        assert det == 12*U**2*(U+6)*(U+10)*(U+15)*quartic
    else:
        assert p == 31
        Q = det.parent()([26, 11, 18, 2, 6, 16, 24, 21, 5, 13, 1, 5, 1])
        assert det == 29*U**2*Q and Q.is_irreducible()
        # Euler's criterion in the polynomial quotient, no root choices.
        residue = U*(U+15)*(U-13)
        assert power_mod_polynomial(residue, (p**12-1)//2, Q) == -1
        # The nonzero two-torsion points are outside the elimination chart.
        # Test the two new characters by the genus-one and genus-two blocks.
        for u, expected in [(-15, (8, 30)), (13, (8, 29))]:
            f = (g*(R//(z-u)))**h
            M = matrix(GF(p), 2, 2, lambda i, j: f[(i+1)*p-1-j])
            assert (((g*(z-u))**h)[p-1], M.det()) == expected
            print('two-torsion', u, 'block determinants', expected)
    print('p =', p, 'determinant', det.factor())


def power_mod_polynomial(base, exponent, modulus):
    result = modulus.parent().one()
    while exponent:
        if exponent % 2:
            result = result*base % modulus
        base = base**2 % modulus
        exponent //= 2
    return result


def check_multiplication():
    """Direct pullback at 31, separate from the character polynomial."""
    k = GF(31)
    z = PolynomialRing(k, 'z').gen()
    R, _, _ = models(z)
    # Slopes at P and through P, 2P, multiplied by v.
    tangent = R.derivative()/2
    z2 = tangent**2/R-2-2*z
    chord = -2*R/(z2-z)-tangent
    z3 = chord**2/R-2-z-z2
    expected = [
        [(1, 0), (2, 1), (1, 0), (2, 0)],
        [(5, 3), (7, 4), (6, 6), (6, 6)],
        [(13, 12), (14, 13), (13, 12), (14, 12)],
    ]
    for level, x in enumerate((z, z2, z3), 1):
        a, b = x.numerator(), z.parent()(x.denominator())
        assert a.degree() == level**2 and a.gcd(b) == 1
        assert (b*R if level == 2 else b).monic().is_square()
        G = (a-48*b)*(a*a+51*a*b+2304*b*b)
        assert G.degree() == 3*level**2 and (G*R).is_squarefree()
        blocks = []
        for f in (G, R*G, z*G, (R//z)*G):
            genus = (f.degree()-1)//2
            H = f**15
            M = matrix(k, genus, genus, lambda i, j: H[31*(i+1)-1-j])
            blocks.append((genus, M.rank()))
        assert blocks == expected[level-1]
        assert sum(g-r for g, r in blocks) == 5
        print('level', level, '(genus, rank)', blocks)


def check_orders():
    # Trace of F^12 for T0 over F_31, then degree of 1+F^12.
    previous, current = 2, -4
    for _ in range(2, 13):
        previous, current = current, -4*current-31*previous
    N = 31**12+1+current
    M = 23**4-1
    assert N == 787662783258361924 and N % 4 == 0 and N % 23 == 6
    assert N % 3 == 1 and (N//2) % 4 == 2
    assert M == 279840 and M % 31 == 3
    assert gcd(N//2, M) == 2
    print('N =', N, 'M =', M, 'gcd(N/2, M) =', gcd(N//2, M))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check_model()
    check_lines()
    check_prime(31)
    check_prime(23)
    check_orders()
    check_multiplication()
