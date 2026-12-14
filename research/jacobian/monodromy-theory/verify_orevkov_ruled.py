"""Exact calculations for the eighteen-sheet ruled surface. SymPy 1.14.0."""

from sympy import Function, Matrix, Poly, Rational, diff, div, expand, symbols


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def intersections():
    # Order from T toward U1, followed by B and the six two-component arms.
    names = "T C1 C2 C3 V U3 U2 U1 B".split()
    weights = [-7, -2, -2, -2, -1, -5, -2, -2, 0]  # B square unused
    edges = list(zip(names[:7], names[1:8])) + [("V", "B")]
    for i in range(6):
        arm, tip = f"A{i}", f"S{i}"
        names += [arm, tip]
        weights += [-2, -1]
        edges += [("T", arm), (arm, tip)]
    m = Matrix.diag(*weights)
    for p, q in edges:
        i, j = names.index(p), names.index(q)
        m[i, j] = m[j, i] = 1
    pole = Matrix([2, 8, 14, 20, 26, 6, 4, 2, 0] + [1, 0]*6)
    require(m*pole == Matrix([0]*8 + [26] + [0, 1]*6), "polar intersections")
    for p in "V C3 C2 C1 U3 U2 U1".split() + [f"{c}{i}" for c in "SA" for i in range(6)]:
        j = names.index(p)
        require(m[j, j] == -1, p)
        if p == "U1":
            require(m[j, names.index("B")] == 4, "branch multiplicity")
        m += m[:, j]*m[j, :]
        m.row_del(j)
        m.col_del(j)
        names.pop(j)
    require(names == ["T", "B"] and m[0, 0] == 3 and m[0, 1] == 13, "boundary")
    # Use K^2=8 to determine the missing square.
    m[1, 1] = 8 + 12*m[0, 1] - 36*m[0, 0]
    f, k = Matrix([-4, 1]), Matrix([-6, 1])
    require(m.det() == -1 and m*f == Matrix([1, 4])
            and f.dot(m*f) == 0 and k.dot(m*f) == -2, "pencil")


def differential_identities():
    x, y = symbols("x y")
    A, B, D, L, R, S = (Function(s)(x) for s in "ABDLRS")
    p, q = A*y**3 + B*y**2 + R*y, D*y**2 + L*y + S
    j = Poly(diff(p, x)*diff(q, y) - diff(p, y)*diff(q, x), y)
    c = 2*D*diff(A, x) - 3*A*diff(D, x)
    require(expand(j.nth(4)-c) == 0, "leading Jacobian")
    N = 2*D*B - 3*A*L
    require(expand(D*diff(N, x)-2*diff(D, x)*N-D*j.nth(3)+2*c*L) == 0,
            "first differential identity")
    k = j.nth(2).subs({B: 0, L: 0}).doit()
    M = 2*D*R - 3*A*S
    require(expand(2*D*diff(M, x)-3*diff(D, x)*M-2*D*k+3*c*S) == 0,
            "second differential identity")


def coefficients():
    x, a, b, u, v, W, Z, r, n, t = symbols("x a b u v W Z r n t")
    H = a*x + b
    q = x**3 + (u*x+v)/2
    I = W*x**2 + Z*x + r
    D = q**2 + I
    d = diff(D, x)
    lhs = div(H**2*(d**2-2*D*diff(d, x)), 4*D, x)[0] - a*H*d
    residual = Poly(lhs + (12*a**2+6*n)*D - (n*x-3*a*b)*d, x)
    e4 = (5*a**2+2*n)*u-6*b**2
    e3 = (6*a**2+3*n)*v+2*a*b*u
    e2 = (6*a**2+4*n)*W
    e1 = (5*a**2+5*n)*Z-4*a*b*W
    terms = [0, 0, e4, e3, e2+u*e4/2, e1+v*e4/2+u*e3/2]
    for i, term in enumerate(terms):
        require(expand(residual.nth(6-i)-term) == 0, f"power {6-i}")
    A = q**3 + 3*q*I/2 + 3*(W**2*x+2*W*Z)/8
    c = Poly(2*D*diff(A, x)-3*A*d, x)
    require(c.degree() == 4, "generic degree")
    require(expand(4*c.nth(4)+15*(-4*r*W+W**2*u-2*Z**2)) == 0, "quartic")
    require(expand(8*c.nth(3)+33*(-4*r*Z+W**2*v+2*W*Z*u)) == 0, "cubic")
    require(expand(c.as_expr().subs({W: 0, Z: 0}) - 3*r**2*diff(q, x)) == 0,
            "zero W and Z")
    case = {a: 1, b: t, n: -Rational(3, 2), u: 3*t**2, v: -4*t**3, Z: -8*t*W/5}
    require(all(expand(e.subs(case)) == 0 for e in (e4, e3, e2, e1)), "nonzero W")
    require(expand(20*c.nth(4).subs(case)-3*W*(100*r+53*W*t**2)) == 0, "first pivot")
    require(expand(10*c.nth(3).subs(case)-33*W*t*(-8*r+17*W*t**2)) == 0, "second pivot")
    require(expand(2*c.nth(2).subs(case).subs({t: 0, r: 0})+3*W**3) == 0, "last pivot")


if __name__ == "__main__":
    intersections()
    differential_identities()
    coefficients()
    print("PASS eighteen-sheet contractions, ruling intersections and quartic graph obstruction.")
