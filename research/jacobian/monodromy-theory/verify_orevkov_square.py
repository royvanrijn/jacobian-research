"""Exact coefficient test for the index-three Orevkov profile. SymPy 1.14.0."""

from sympy import Integer, Poly, QQ, diff, expand, symbols

x, z, u, c, lam, m, b, v, d, s = symbols("x z u c lam m b v d s")
a = x - u*z
target = (a**3*z - m*a**2 - b*a - d)**2
t = z*(x*x - z*z) + 2*z*(c*x - lam*z) + v*z - m*x


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def lower(k, g, zero, equations):
    residual = (target - diff(g, x)*diff(t, z) + diff(g, z)*diff(t, x)).subs(zero)
    p = Poly(residual, x, z)
    r = [p.nth(i, k+1-i) for i in range(k+2)]
    piece = Integer(0)
    obstructions = []
    for i in range(k, -1, -1):
        lead = 3*i - 2*k
        if not lead:
            obstructions.append(r[i+1])
            continue
        coefficient = expand(r[i+1]/Integer(lead))
        piece += coefficient*x**i*z**(k-i)
        if i:
            r[i-1] += 3*i*coefficient
    obstructions.append(r[0])
    require(len(obstructions) == len(equations), "obstruction count")
    for value, expected in zip(obstructions, equations):
        # The displayed equation may differ by a nonzero rational factor.
        left = Poly(expand(value), u, c, lam, m, b, v, d, domain=QQ)
        right = Poly(expected, u, c, lam, m, b, v, d, domain=QQ)
        require(not left.is_zero and left.monic() == right.monic(), f"degree {k+1}")
    return (g + piece).subs(zero)


def check():
    f = 11*s**3 - 45*s**2 + 81*s + 81
    values = [int(f.subs(s, j)) % 13 for j in range(13)]
    require(values == [3, 11, 8, 8, 12, 8, 10, 6, 10, 10, 7, 2, 9], "cubic")
    g = lower(7, Integer(0), {}, [f.subs(s, u**2)])
    # Keep both weight-one conditions until the resonance has forced c = 0.
    g = lower(6, g, {}, [c, c*(33*u**5 - 110*u**3 + 165*u)
                         + lam*(-30*u**4 + 120*u**2 + 230)])
    A = 77*u**5 - 330*u**3 + 1485*u
    L = -105*u**4 + 486*u**2 + 1971
    zero = {c: 0, lam: 0}
    g = lower(5, g, zero, [m*A + v*L])
    g = lower(4, g, zero, [b*(5*u**4 - 18*u**2 - 27)])
    H, U = 154*u**3 - 462*u, 7*u**4 - 105*u**2 + 126
    V, W = -110*u**3 + 1650*u, 99*u**2 + 1749
    lower(3, g, {**zero, b: 0}, [d + u*m*m + m*v, H*d + U*m*m + V*m*v + W*v*v])
    bracket = H*(A*L - u*L**2) + U*L**2 - V*A*L + W*A**2
    modulus = Poly(f.subs(s, u**2), u, modulus=13)
    residue = Poly(bracket, u, modulus=13).rem(modulus)
    require(residue == Poly(2*u**4 + 3*u**2 + 2, u, modulus=13), "final remainder")
    print("PASS quartic square, homogeneous equations in degrees 8 through 4, "
          "irreducible cubic and final residue modulo 13")


if __name__ == "__main__":
    check()
