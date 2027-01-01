"""Check the height lattice, the two good reductions and the rank-31 specialization."""

import json
from pathlib import Path

from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    PolynomialRing,
    matrix,
    prime_range,
    vector,
)


def load():
    data = json.loads(Path("model.json").read_text())
    R = PolynomialRing(QQ, "t")
    K = R.fraction_field()

    def val(r):
        return K(R(r["numerator"]) / R(r["denominator"]))

    E = EllipticCurve(K, [val(a) for a in data["a_invariants"]])
    points = [E([val(c) for c in r]) for r in data["basis_weierstrass_coordinates"]]
    assert len(points) == 17 and QQ(data["specialization_parameter"]) == 0
    return data, E, points


def heights(data, E, points):
    R = E.base_ring().ring()
    A, B = R(-E.c4() / 48), R(-E.c6() / 864)
    delta = -16 * (4 * A**3 + 27 * B**2)
    assert (A.degree(), B.degree(), delta.degree()) == (8, 12, 24)
    assert delta.is_squarefree() and A.gcd(delta).degree() == 0
    model = EllipticCurve(E.base_ring(), [A, B])
    short = [model(P[0] + E.b2() / 12, P[1] + (E.a1() * P[0] + E.a3()) / 2) for P in points]

    def height(x):
        return max(x.numerator().degree(), x.denominator().degree() + 4)

    H = matrix(QQ, 17)
    for i, P in enumerate(short):
        H[i, i] = height(P[0])
        for j, Q in enumerate(short[:i]):
            assert P[0] != Q[0]
            x = ((P[1] + Q[1]) / (P[0] - Q[0])) ** 2 - P[0] - Q[0]
            H[i, j] = H[j, i] = (H[i, i] + H[j, j] - height(x)) / 2
    assert H == matrix(QQ, data["generic_height_gram"])
    assert H.is_positive_definite() and H.det() == 1092
    H = H.change_ring(ZZ)
    assert all(v % 2 == 0 for v in H.diagonal())
    radical = H.change_ring(GF(2)).right_kernel_matrix()
    assert radical.nrows() == 1
    half = vector(QQ, list(map(ZZ, radical[0]))) / 2
    assert half * H * half == 45
    print("PASS 24 simple bad fibres, height determinant 1092, half norm 45", flush=True)
    return A, B


def specialize(data, E, points):
    F = EllipticCurve(QQ, data["fibre"])
    assert [a(0) for a in E.a_invariants()] == list(F.a_invariants())
    public = [F(QQ(a), QQ(b)) for a, b in data["points"]]
    W = matrix(ZZ, data["basis_embedding_in_public_D"])
    assert len(public) == W.nrows() == 31 and W.ncols() == 17
    assert list(W.smith_form()[0].diagonal()) == [1] * 17
    for P, col in zip(points, W.columns()):
        image = F(P[0](0), P[1](0))
        assert image == sum((n * Q for n, Q in zip(col, public) if n), F(0))
    rows = []
    odd = None
    for p in prime_range(5, 5000):
        if F.discriminant() % p == 0:
            continue
        if any(c.denominator() % p == 0 for P in public for c in P.xy()):
            continue
        T = F.change_ring(GF(p))
        size = T.cardinality()
        if size % 2:
            odd = p
        if size % 4 != 2:
            continue
        rows.append([int(bool((size // 2) * T(P[0], P[1]))) for P in public])
        if odd and matrix(GF(2), rows).rank() == 31:
            break
    assert odd and matrix(GF(2), rows).rank() == 31
    print(
        "PASS t=0, primitive 17-column embedding and 31 independent points",
        "using",
        len(rows),
        "rows through",
        p,
        "and odd order at",
        odd,
        flush=True,
    )


def count(A, B, p, n):
    F = GF(p**n, "v")
    q = F.order()
    R = PolynomialRing(F, "t")
    a, b = R(A), R(B)
    total = ZZ(0)
    for t in list(F) + [None]:
        u, v = (a[8], b[12]) if t is None else (a(t), b(t))
        if 4 * u**3 + 27 * v**2:
            total += EllipticCurve(F, [u, v]).cardinality()
        else:
            assert u
            root = -3 * v / (2 * u)
            total += q if (3 * root).is_square() else q + 2
    return total


def upper(A, B):
    discriminants = []
    for p, first, second, expected in [
        (149, 24636, 493345524, -248),
        (151, 25276, 520355556, -244),
    ]:
        R = PolynomialRing(GF(p), "t")
        a, b = R(A), R(B)
        D = 4 * a**3 + 27 * b**2
        assert D.degree() == 24 and D.is_squarefree() and a.gcd(D).degree() == 0
        assert count(A, B, p, 1) == first and count(A, B, p, 2) == second
        s = first - 1 - p**2 - 19 * p
        t = second - 1 - p**4 - 19 * p**2
        assert [e for e in (-1, 1) if t == s * s - 2 * e * p * s] == [-1]
        trace = s + p
        assert trace == expected and trace % p and abs(trace) < 2 * p
        discriminants.append(trace**2 - 4 * p * p)
        print("PASS", p, first, second, trace, flush=True)
    ratio = QQ(discriminants[1]) / discriminants[0]
    assert ratio == QQ(29) / 25 and not ratio.is_square()
    print("PASS distinct discriminant classes, ratio", ratio)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data, E, points = load()
    A, B = heights(data, E, points)
    specialize(data, E, points)
    upper(A, B)
