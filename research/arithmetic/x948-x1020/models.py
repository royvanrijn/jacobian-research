"""Recover the two marked fibrations and load their generic or specialized fibres in Sage."""

import json
from pathlib import Path
import sys
from sage.all import (
    EllipticCurve,
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    Zmod,
    identity_matrix,
    matrix,
    vector,
)

here = Path(__file__).resolve().parent

r = QQ(203702) / 35733
e = (r * r - 106) / 84
la = QQ(1115965697) / 2039997255
mu = -QQ(186544085931511) / 182748398174889


def chart(K, v):
    """Solve the triangular degree and marked-fibre equations for f, g, a, c."""
    R = PolynomialRing(K, "t")
    t = R.gen()
    a0, a2, a3, a4, a5 = map(K, v)
    a = R([a0, K(e**2 / 3) - a0 - a2 - a3 - a4 - a5 - 1, a2, a3, a4, a5, 1])
    B = 3 * a**2
    f = -B.truncate(5)
    c = t**9
    for j in range(8, 4, -1):
        c -= ((c**2 - a**3 - a * f)[9 + j] / K(2)) * t**j
    # Change c_5 and f_8 together to keep g_14 zero.
    f8 = -2 * c(1)
    c += f8 / K(2) * t**5
    f += f8 * t**8
    f += (c**2 - a**3 - a * f)[13] * t**7
    f -= (B + f)(1) * t**5
    f -= ((B + f).derivative()(1) + 2 * K(e) * c.derivative()(1)) * (t**6 - t**5)
    return f, c**2 - a**3 - f * a, a, c


def equations(K, v):
    f, g, _, _ = chart(K, v)
    D = -4 * f**3 - 27 * g**2
    t = f.parent().gen()
    return [D(t + K(s))[j] for s, n in [(la, 3), (mu, 4)] for j in range(n)]


def recover():
    """Double the 41-adic precision, solving all seven equations in five variables."""
    m = 41
    v = [26, 35, 10, 9, 0]
    for _ in range(9):
        R = Zmod(m * m)
        y = vector(R, equations(R, v))
        assert all(ZZ(z) % m == 0 for z in y)
        columns = []
        for row in identity_matrix(5):
            d = vector(R, equations(R, vector(R, v) + m * vector(R, row))) - y
            columns.append([ZZ(z) // m for z in d])
        J = matrix(Zmod(m), columns).transpose()
        assert J.change_ring(GF(41)).rank() == 5
        delta = J.solve_right(vector(Zmod(m), [-ZZ(z) // m for z in y]))
        v = [ZZ(x) + m * ZZ(z) for x, z in zip(v, delta)]
        m *= m
        try:
            w = [x.rational_reconstruction(ZZ(m)) for x in v]
        except (ValueError, ArithmeticError):
            continue
        if not any(equations(QQ, w)):
            return w
    raise AssertionError("Unable to recover rational parameters")


def check_x1020():
    sys.path.insert(1, str(here.parent / "x1092"))
    from rank import count

    data = json.loads((here / "x1020.json").read_text())
    params = recover()
    assert params == list(map(QQ, data["parameters"]))
    f, g, a, c = chart(QQ, params)
    assert polynomials("x1020") == (f, g, [(a, c)])
    B = 3 * a**2 + f
    assert (f.degree(), g.degree(), a.degree(), c.degree()) == (8, 12, 6, 9)
    assert not B.truncate(5) and not c.truncate(5)
    assert a(1) == e**2 / 3 and B(1) == c(1) == B.derivative()(1) + 2 * e * c.derivative()(1) == 0
    assert all(c(s) or B(s) for s in (la, mu))
    for K in (QQ, GF(41), GF(59)):
        R = PolynomialRing(K, "t")
        t = R.gen()
        u, v = R(f), R(g)
        loc = [K(s) for s in (0, 1, la, mu)]
        assert len(set(loc)) == 4
        D = 4 * u**3 + 27 * v**2
        assert D.degree() == 24 and u.gcd(D).degree() == 0
        for s, m in zip(loc, [10, 3, 3, 4]):
            D, rem = D.quo_rem((t - s) ** m)
            assert not rem and D(s) and (-9 * v(s) / (2 * u(s))).is_square()
        assert D.degree() == 4 and D.is_squarefree()
    for p, sizes in [(41, [2436, 2860376]), (59, [4548, 12193016])]:
        assert [count(f, g, p, n) + 16 * p**n for n in (1, 2)] == sizes
    print("PASS X1020 chart, discriminant orders, tangents and four archived counts")
    return f, g, a, c


def polynomials(name):
    """Read the marked short Weierstrass equation in its original base coordinate."""
    R = PolynomialRing(QQ, "t")
    if name not in ("x948", "x1020"):
        raise ValueError(name)
    data = json.loads((here / (name + ".json")).read_text())
    sections = (
        json.loads((here / "x948-sections.json").read_text())["sections"]
        if name == "x948"
        else [data]
    )
    A, B = [R(data[s + "_coefficients_low_to_high"]) for s in ("A", "B")]
    P = []
    for i, s in enumerate(sections):
        if name == "x948":
            assert s["basis_index"] == i
        x = R(s["x_coefficients_low_to_high"])
        if "chord" in s:
            h = s["chord"]
            x0, y0 = P[h["reference_basis_index"]]
            y = y0 + R(h["slope_coefficients_low_to_high"]) * (x - x0)
        else:
            y = R(s["y_coefficients_low_to_high"])
        assert y * y == x**3 + A * x + B
        P.append((x, y))
    return A, B, P


def load_surface(name, t0=None):
    """Return a Sage elliptic curve and the marked points in file order.

    With no t0 the field is Q(t). For a finite rational t0, require a
    smooth fibre, then return an elliptic curve and points over Q.
    """
    A, B, points = polynomials(name)
    if t0 is None:
        field = A.parent().fraction_field()
        value = field
    else:
        field = QQ
        t0 = QQ(t0)

        def value(f):
            return f(t0)

    if not value(4 * A**3 + 27 * B**2):
        raise ValueError("Singular fibre")
    E = EllipticCurve(field, [value(A), value(B)])
    return E, [E(value(x), value(y)) for x, y in points]


def check_x948():
    A, B, P = polynomials("x948")
    R = A.parent()
    t = R.gen()
    D = 4 * A**3 + 27 * B**2
    assert D.degree() == 24 and D.is_squarefree() and len(P) == 17
    H = 4 * identity_matrix(QQ, 17)
    for i, (x, y) in enumerate(P):
        assert x.degree() <= 4
        for j, (u, v) in enumerate(P[:i]):
            d = ((y + v) / (x - u)) ** 2 - x - u
            height = max(d.numerator().degree(), d.denominator().degree() + 4)
            H[i, j] = H[j, i] = 4 - QQ(height) / 2
    assert H.det() == 948 and H.is_positive_definite()
    # Chord through P2 and -P17, followed by reflection.
    (x, y), (a, b) = P[1], P[16]
    h = (y + b) / (x - a)
    u = h * h - x - a
    v = h * (x - u) - y
    t0 = QQ(55) / 13
    assert u.denominator().monic() == (t - t0) ** 2

    def change(w, n):
        return R(t**n * w(t0 + 1 / t))

    print("PASS 17 marked sections, degree matrix of determinant 948 and pole of P2 - P17")
    return change(A, 8), change(B, 12), change(u, 4), change(v, 6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    checks = {"x948": check_x948, "x1020": check_x1020}
    for name in sys.argv[1:] or checks:
        checks[name]()
        E, points = load_surface(name)
        assert len(points) == (17 if name == "x948" else 1)
        if name == "x948":
            fibre, P = load_surface(name, -QQ(9529) / 5471)
            assert len(set(P)) == 17
        else:
            try:
                load_surface(name, 0)
            except ValueError:
                pass
            else:
                raise AssertionError("Expected singular fibre at 0")
            assert len(load_surface(name, 2)[1]) == 1
