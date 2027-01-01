"""Verify the model change, marked basis, saturation obstruction and Picard bound."""

import hashlib
import json
import sys

from sage.all import GF, QQ, ZZ, PolynomialRing, identity_matrix, matrix, vector

from surface import (
    DATA,
    HERE,
    SCALE,
    M,
    compact_point,
    load_surface,
    original_point,
    polynomials,
    transform,
)

sys.path.insert(1, str(HERE.parent / "x1092"))
from rank import count


def original_digest(A, B, points):
    def coeff(f):
        return list(map(str, f.list()))

    data = [coeff(A), coeff(B), [[coeff(x), coeff(y)] for x, y in points]]
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def coordinates():
    A, B, P = polynomials()
    a, b, Q = polynomials(original=True)
    assert original_digest(a, b, Q) == DATA["original_sha256"]
    assert len(P) == len(Q) == 17
    for l, r, k in [(a, A, 4), (b, B, 6)] + [
        (s, t, k) for p, q in zip(P, Q) for s, t, k in zip(q, p, (2, 3))
    ]:
        assert transform(l, k, M, SCALE, A.parent()) == r
    for f, g, pts, digits in [(A, B, P, 44), (a, b, Q, 5347)]:
        assert (f.degree(), g.degree()) == (8, 12)
        assert f.denominator() == g.denominator() == 1
        assert max(len(str(abs(c))) for c in f.list() + g.list()) == digits
        for x, y in pts:
            assert x.degree() <= 4 and y.degree() <= 6 and y * y == x**3 + f * x + g
    for original in (False, True):
        E, points = load_surface(original=original)
        assert len(set(points)) == 17
        assert all(p.curve() == E for p in points)
    _, points = load_surface(0)
    u = original_point(QQ(0), QQ(0), QQ(0))[0]
    _, old = load_surface(u, original=True)
    for p, q in zip(points, old):
        assert original_point(0, *p.xy()) == (u, *q.xy())
        assert compact_point(u, *q.xy()) == (0, *p.xy())
    print(
        "PASS original coefficient digest, change of base, 17 identities on both models and fibre at r=0"
    )
    return A, B, P


def lattice(points):
    G = 4 * identity_matrix(ZZ, 17)
    for i, (x, y) in enumerate(points):
        for j, (a, b) in enumerate(points[:i]):
            dx, dy = x - a, y - b
            assert dx and dy
            finite = dx.gcd(dy).degree()
            infinity = min(4 - dx.degree(), 6 - dy.degree())
            G[i, j] = G[j, i] = 2 - finite - infinity
            # Polarization gives a second calculation in the generic fibre.
            h = ((y + b) / dx) ** 2 - x - a
            assert 8 - 2 * G[i, j] == max(h.numerator().degree(), 4 + h.denominator().degree())
    assert G == matrix(ZZ, DATA["gram"]) and G.is_positive_definite() and G.det() == 1020
    radical = G.change_ring(GF(2)).right_kernel_matrix()
    assert radical.nrows() == 1
    half = vector(QQ, list(map(ZZ, radical[0]))) / 2
    assert half * G * half == 7
    print("PASS height determinant 1020 and unique possible half-coset of odd norm 7")


def upper(A, B):
    discriminants = []
    for p, n1, n2, a in [(131, 19272, 294870324, -248), (139, 21592, 373702644, -232)]:
        R = PolynomialRing(GF(p), "r")
        f, g = R(A), R(B)
        D = 4 * f**3 + 27 * g**2
        assert D.degree() == 24 and D.is_squarefree() and not f.gcd(D).degree()
        assert count(A, B, p, 1) == n1 and count(A, B, p, 2) == n2
        s = n1 - 1 - p**2 - 19 * p
        t = n2 - 1 - p**4 - 19 * p**2
        assert [sign for sign in (-1, 1) if t == s**2 - 2 * sign * p * s] == [-1]
        assert a == s + p and a % p and abs(a) < 2 * p
        discriminants.append(ZZ(a**2 - 4 * p * p).squarefree_part())
        print("PASS good reduction", p, n1, n2, a, discriminants[-1], flush=True)
    assert discriminants == [-1785, -5865]
    assert not (QQ(discriminants[0]) / discriminants[1]).is_square()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    A, B, P = coordinates()
    lattice(P)
    upper(A, B)
