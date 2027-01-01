"""X1020 in the compact parameter r or the recovered degree-20 parameter u."""

import json
from pathlib import Path

from sage.all import QQ, EllipticCurve, PolynomialRing, matrix, vector

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "model.json").read_text())
M = matrix(QQ, DATA["change"]["M"])
SCALE = QQ(DATA["change"]["c"])


def transform(f, k, M, c, R):
    """Substitute the linear forms in the binary form of degree 2k and divide by c^k."""
    a, b = M * vector([R.gen(), R.one()])
    assert f.degree() <= 2 * k and c and M.det()
    return R(sum(v * a**i * b ** (2 * k - i) for i, v in enumerate(f.list())) / c**k)


def polynomials(original=False):
    """Return A, B and 17 polynomial pairs, in the order of the physical marking."""
    R = PolynomialRing(QQ, "r")
    A, B = R(DATA["A"]), R(DATA["B"])
    P = [(R(x), R(y)) for x, y in DATA["points"]]
    if not original:
        return A, B, P
    U = PolynomialRing(QQ, "u")
    inverse = M.inverse()

    def recover(f, k):
        return transform(f, k, inverse, 1 / SCALE, U)

    return recover(A, 4), recover(B, 6), [(recover(x, 2), recover(y, 3)) for x, y in P]


def load_surface(parameter=None, *, original=False):
    """Return the generic elliptic curve and points, or their smooth finite specialization."""
    A, B, P = polynomials(original)
    if parameter is None:
        field = A.parent().fraction_field()
        value = field
    else:
        field = QQ
        parameter = QQ(parameter)

        def value(f):
            return f(parameter)

    a, b = value(A), value(B)
    if not 4 * a**3 + 27 * b**2:
        raise ValueError("Singular fibre")
    E = EllipticCurve(field, [a, b])
    return E, [E(value(x), value(y)) for x, y in P]


def compact_point(u, w, v, *, field=QQ):
    """Change an affine point from the archived u model to the compact r model."""
    a, b = M.inverse().change_ring(field) * vector(field, [u, 1])
    if not b:
        raise ValueError("Point above r=infinity")
    h = 1 / (b * b * field(SCALE))
    return a / b, w * h**2, v * h**3


def original_point(r, x, y, *, field=QQ):
    """Change an affine point from the compact r model to the archived u model."""
    a, b = M.change_ring(field) * vector(field, [r, 1])
    if not b:
        raise ValueError("Point above u=infinity")
    h = field(SCALE) / (b * b)
    return a / b, x * h**2, y * h**3
