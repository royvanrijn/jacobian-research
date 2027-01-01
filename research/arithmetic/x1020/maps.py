"""Convert the recovered pointed cubic to Weierstrass form and identify its marked basis."""

from sage.all import GF, QQ, EllipticCurve, PolynomialRing, matrix, vector

from pencil import PENCIL, check_relation, marking, numerators, restrictions, source
from surface import compact_point, original_point, polynomials


def cubic(u):
    """Coefficients of Z^i X^j Y^(3-i-j) obtained by setting N1=uZ and cancelling Z."""
    parts = [[u.parent().zero() for j in range(4 - i)] for i in range(3)]
    for (a, b, j, k), v in PENCIL["quartic"]:
        assert a + b >= 1 and j + k >= 1 and a + b + j + k == 4
        parts[a + b - 1][j] += u.parent()(QQ(v)) * u**b
    return parts


def binary(row, x, y):
    return sum(c * x**i * y ** (len(row) - 1 - i) for i, c in enumerate(row))


class Projection:
    """Projection from [1:0:0]. Coefficients work generically or on a smooth fibre."""

    def __init__(self, u):
        self.u = u
        C, Q, L = cubic(u)
        self.C, self.Q, self.L = C, Q, L
        self.l2, self.l1 = L
        T = PolynomialRing(u.parent(), "T").gen()
        X, Y = T - self.l2, self.l1
        self.Qnew = binary(Q, X, Y)
        D = self.Qnew**2 - 4 * self.l1 * T * binary(C, X, Y)
        self.q = -self.Qnew[0]
        self.d, self.c, self.b, self.a = [D[i] for i in range(1, 5)]
        assert D[0] == self.q**2
        if not self.l1 or not self.q:
            raise ValueError("Degenerate projection chart")

    def forward(self, Z, X, Y):
        l, q, d, c, b = self.l1, self.q, self.d, self.c, self.b
        L = binary(self.L, X, Y)
        Q = binary(self.Q, X, Y)
        assert not (Z * Z * L + Z * Q + binary(self.C, X, Y))
        W = l * l * (2 * L * Z + Q)
        n2 = 2 * q * (W + q * Y * Y) + d * L * Y
        n3 = (
            4 * q * q * (W + q * Y * Y) * Y
            + d * (W + 3 * q * Y * Y) * L
            + 2 * q * c * L * L * Y
            + q * b * L**3
        )
        h = l * L
        inv = h.inverse_of_unit() if hasattr(h, "inverse_of_unit") else 1 / h
        return (9 * n2 + 3 * c * L * L) * inv**2, 27 * n3 * inv**3

    def inverse(self, w, v):
        x = (self.l1**2 * w - 3 * self.c) / 9
        y = self.l1**3 * v / 27
        T = (2 * self.q * y + self.d * x + 2 * self.q**2 * self.b) / (
            x * x - 4 * self.q**2 * self.a
        )
        V = (x * T**2 - self.d * T - 2 * self.q**2) / (2 * self.q)
        return (V - self.Qnew(T)) / (2 * self.l1 * T), T - self.l2, self.l1

    def residual_tangent(self):
        # The second branch at T=0 has V=-q. Its image is the sum of a line section.
        q, c, d, b = self.q, self.c, self.d, self.b
        x = -c + d * d / (4 * q * q)
        y = -(d * x + 2 * q * q * b) / (2 * q)
        return (9 * x + 3 * c) / self.l1**2, 27 * y / self.l1**3


def from_source(t, x, y, *, original=False, field=QQ):
    """Map a source point on the dense affine chart to the recovered fibration."""
    t, x, y = map(field, (t, x, y))
    f, g, _, _ = source()
    if y * y != x**3 + f.change_ring(field)(t) * x + g.change_ring(field)(t):
        raise ValueError("Point off the source equation")

    def evaluate(entries):
        return sum(field(QQ(c)) * t**j * x**k * y**h for (j, k, h), c in entries)

    n0, n1, n2, n3 = map(evaluate, PENCIL["forms"])
    u = n1 / n0
    w, v = Projection(u).forward(n0, n2, n3)
    if original:
        return u, w, v
    return compact_point(u, w, v, field=field)


def universal():
    # Clear all denominators and reduce modulo V^2-D(T).
    R = PolynomialRing(QQ, "a,b,c,d,q,T")
    a, b, c, d, q, T = R.gens()
    V = PolynomialRing(R, "V").gen()
    relation = V**2 - (a * T**4 + b * T**3 + c * T**2 + d * T + q**2)
    X = 2 * q * (V + q) + d * T
    Y = 4 * q * q * (V + q) + d * (V + 3 * q) * T + 2 * q * c * T * T + q * b * T**3
    h = b * d - 4 * q * q * a
    k = q * q * b * b + a * d * d - 4 * q * q * a * c
    assert not (Y**2 - X**3 - c * X**2 * T**2 - h * X * T**4 - k * T**6) % relation
    assert (
        not (2 * q * Y + d * X * T + 2 * q * q * b * T**3 - X**2 + 4 * q * q * a * T**4) % relation
    )
    assert X - d * T - 2 * q * q == 2 * q * V


def verify_projection(A, B):
    universal()
    data = Projection(A.parent().gen())
    l, q, a, b, c, d = data.l1, data.q, data.a, data.b, data.c, data.d
    h = b * d - 4 * q * q * a
    k = q * q * b * b + a * d * d - 4 * q * q * a * c
    assert l**4 * A == 81 * (h - c * c / 3)
    assert l**6 * B == 729 * (k - c * h / 3 + 2 * c**3 / 27)
    print("PASS universal quartic substitution, inverse and recovered coefficients", flush=True)


def trace(degree, forms, proj, E):
    """Sum the points in a reduced fibre of a component, as a divisor on the cubic."""
    K = E.base_ring()
    R = PolynomialRing(K, "z")
    z = R.gen()
    p = [R(f) for f in forms]
    g = p[1] - proj.u * p[0]
    assert g.degree() == degree and g.is_squarefree()
    g = g.monic()
    Q = R.quotient(g, "r")
    inv = Q(p[0]).inverse_of_unit()
    w, v = proj.forward(Q.one(), Q(p[2]) * inv, Q(p[3]) * inv)
    assert v * v == w**3 + E.a4() * w + E.a6()

    def vec(x):
        cs = x.list()
        return vector(K, cs + [K.zero()] * (degree - len(cs)))

    powers = matrix(K, [vec(w**i) for i in range(degree)]).transpose()
    assert powers.is_invertible()
    U = z**degree - R(list(powers.solve_right(vec(w**degree))))
    V = R(list(powers.solve_right(vec(v))))
    assert not U(w) and V(w) == v
    while U.degree() > 1:
        W, rem = (z**3 + E.a4() * z + E.a6() - V**2).quo_rem(U)
        assert not rem and W and W.degree() < U.degree()
        U = W.monic()
        V = (-V) % U
    return E(0) if not U.degree() else E(-U[0], V(-U[0]))


def labels(A, B, points, components, transition):
    K = GF(1013)
    R = PolynomialRing(K, "u")
    u = R.gen()
    a, b = R(A), R(B)
    D = 4 * a**3 + 27 * b * b
    assert D.degree() == 24 and D.is_squarefree()
    reduced = [(R(x), R(y)) for x, y in points]
    for x, y in reduced:
        # Injectivity of the linearized section identity in bidegrees (4,6).
        tests = [(3 * x * x + a) * u**i for i in range(5)] + [2 * y * u**j for j in range(7)]
        assert matrix(K, [[h[j] for j in range(13)] for h in tests]).rank() == 12
    samples = [0, 1, 2, 4, 6, 9, 10]
    assert len(set(map(K, samples))) == 7
    for t in map(K, samples):
        E = EllipticCurve(K, [a(t), b(t)])
        proj = Projection(t)
        values = [trace(deg, forms, proj, E) for deg, forms in components]
        values.append(E(*proj.residual_tangent()))
        assert len(values) == 17
        for row, (x, y) in zip(transition.rows(), reduced):
            point = sum((n * P for n, P in zip(row, values)), E(0))
            assert point == E(x(t), y(t))
        assert -values[1] == E(reduced[0][0](t), reduced[0][1](t))
    print(
        "PASS 17 ordered labels by component traces at seven fibres modulo 1013 and unique lifting"
    )


def examples():
    """Test the affine map on 2P at three values of the original source coordinate."""
    A, B, _ = polynomials()
    for field in (QQ, GF(1013)):
        f, g, a, c = [p.change_ring(field) for p in source()]
        for t in map(field, [2, 3, 4]):
            E = EllipticCurve(field, [f(t), g(t)])
            x, y = (2 * E(a(t), c(t))).xy()
            r, X, Y = from_source(t, x, y, field=field)
            assert Y * Y == X**3 + A.change_ring(field)(r) * X + B.change_ring(field)(r)
            u, w, v = original_point(r, X, Y, field=field)
            assert (u, w, v) == from_source(t, x, y, original=True, field=field)
            projection = Projection(u)
            assert projection.forward(*projection.inverse(w, v)) == (w, v)
    print("PASS source-point images and cubic round trips over Q and F_1013")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    A, B, points = polynomials(original=True)
    inputs = numerators()
    check_relation(inputs)
    components, transition = restrictions(inputs, *marking())
    verify_projection(A, B)
    labels(A, B, points, components, transition)
    examples()
