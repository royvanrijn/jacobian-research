"""Exact coefficient checks for TC2 and TC3. Run with sage -python."""
from sage.all import GF, PolynomialRing, QQ, ZZ, matrix


def check_genus_two():
    X, u, v, h = PolynomialRing(QQ, "X,u,v,h").gens()
    m = (h-v)*(u**2-v)
    s = -u**3+3*u*v
    Q = X**2+s*X+v**3
    R = X**2+(s+(h-v)*u)*X+h*v**2
    ell = u*(h+v-2*u**2/3)
    d = (3*h**3-3*h*u**4+9*h*u**2*v-9*h*v**2+u**6-3*u**4*v+3*v**3)/9
    a = ell**3-3*d*ell-(2*h**3*u**3-3*h**3*u*v-3*h**2*u**3*v+6*h**2*u*v**2)
    p = (X+ell)**3-3*d*(X+ell)-a
    assert R**3 == h**3*Q**2+p*X*Q+m**3*X**2
    assert (u**2-v)*(R-Q) == m*(u*X+v**2)
    # Substitute U = u^2 in the cubic after checking that no odd powers occur.
    U, V, H, e, j = PolynomialRing(QQ, "U,V,H,e,j").gens()
    cubic = 3*H**3-3*H*U**2+9*H*U*V-9*H*V**2+U**3-3*U**2*V+3*V**3
    assert cubic(u**2, v, h, 0, 0) == 9*d
    assert cubic(3*e, V, -V+3*j, e, j) == 9*(
        V**3+9*j**3-9*j**2*V+3*e**3-9*e**2*j+e*(9*j*V-3*V**2))
    assert [q(0, 3, 4, -1) for q in (d, ell, a, h*m)] == [1, -9, -648, 25]
    print("Genus-two norm, depressed cubic and normalization passed.")


def check_local_norms():
    # Keep pi formal, replacing 3 by -pi^2 in the binomial expansion.
    P = PolynomialRing(ZZ, "pi,Y,c,B,C")
    pi, Y, c, B, C = P.gens()
    assert (1+pi*Y)**3-1-pi**3*c == (
        pi**3*(Y**3-pi*Y**2-Y-c)+(3+pi**2)*(pi*Y+pi**2*Y**2))
    assert (Y+pi)**3-(1+pi**2*c)*Y**3 == (
        -pi**2*(c*Y**3+pi*Y**2+pi**2*Y-pi)+(3+pi**2)*(pi*Y**2+pi**2*Y))
    # Multiplication by beta for the monic polynomial with 1/c replaced by q.
    q = c  # The -3*B*C term below drops because 3 = -pi^2.
    M = matrix(P, [[0, 0, pi*q], [1, 0, -pi**2*q], [0, 1, -pi*q]])
    norm = (1+B*M+C*M**2).det()
    assert norm.subs({pi: 0}) == 1
    assert norm.derivative(pi).subs({pi: 0}) == q*(B**3-B-3*B*C)
    k = GF(9, "i", modulus=[1, 0, 1])
    assert {x**3-x for x in k} == {x for x in k if x.trace() == 0}
    assert k(1).trace() == 2
    print("Both local equations, norm determinant and residue trace passed.")


def check_example():
    z = PolynomialRing(QQ, "z").gen()
    F = (z**2+648*z+1)**2-4*25**3*z**2
    assert F == (z**2+398*z+1)*(z**2+898*z+1) and F.is_squarefree()
    G = F(z**3)
    B = z**2+9*z+1
    A = B*(z**6+648*z**3+1)-2*z**2*(B**2+9*z*B+64*z**2)
    C = B**2-6*z*B-16*z**2
    assert C == (z**2+z+1)*(z**2+11*z+1)
    assert G.is_squarefree() and C.is_squarefree()
    assert A.gcd(B) == C.gcd(z*G) == 1
    assert A**2-G*B**2 == -4*z**2*C**3
    assert all(f(0) == f.leading_coefficient() == 1 for f in (A, B, G, C))
    assert [f.degree() for f in (A, B, G, C)] == [8, 2, 12, 4]
    # At both positive points the order of the ratio is -2.
    assert 2*A.degree()-(2+3*C.degree()) == 2
    print("Quartic norm, smoothness, coprimality and endpoint data passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate")
    check_genus_two()
    check_local_norms()
    check_example()
