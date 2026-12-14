"""SageMath 10.9. Test truncated series equations and independence in small boxes."""

from itertools import product
from math import comb

from sage.all import GF, PolynomialRing, matrix


def rank_check(polys, a, c, *, homogeneous=False):
    """A full rank minor at y=x^p=0 suffices over k(y)."""
    ring = polys[0].parent()
    x = ring.gen()
    count = (a + 1) * comb(len(polys) - (1 if homogeneous else 0) + c, c)
    rows = 4 * count
    assert rows <= ring.characteristic()
    cols = []
    for powers in product(range(c + 1), repeat=len(polys)):
        if sum(powers) > c or (homogeneous and sum(powers) != c):
            continue
        term = ring.one()
        for H, j in zip(polys, powers):
            term = (term * H.truncate(rows) ** j).truncate(rows)
        for i in range(a + 1):
            col = (x**i * term).truncate(rows)
            cols.append([col[t] for t in range(rows)])
    assert len(cols) == count
    assert matrix(ring.base_ring(), cols).rank() == count
    return count


def chains(p):
    x = PolynomialRing(GF(p), "x").gen()
    a, c = 2, 2
    ell = [0] + [pow(i, -1, p) for i in range(1, p)]
    exp = [0]
    f = 1
    for j in range(1, p):
        f = f * ell[j] % p
        exp.append(f)
    L, E = [], []
    A, C = a, c
    for r in range(1, 4):
        L.append(x.parent()(ell))
        E.append(x.parent()(exp))
        if r == 1:
            assert x * (1 - x) * L[0].derivative() == x - x**p
            assert x * E[0].derivative() == x * E[0] + x + x**p
        else:
            assert x * L[-1].derivative() == L[-2]
            assert x * E[-1].derivative() == E[-2]
        A, C = (2 * A + 2) * C, 2 * C * C
        assert max(A, C) < p
        print(
            f"p={p}, r={r}, logarithm and exponential ranks:",
            rank_check(L, a, c),
            rank_check(E, a, c),
        )
        ell = [0] + [v * pow(i, -1, p) % p for i, v in enumerate(ell[1:], 1)]
        exp = [0] + [v * pow(i, -1, p) % p for i, v in enumerate(exp[1:], 1)]


def second_order(p):
    K = GF(p**2, "w")
    w = K.gen()
    x = PolynomialRing(K, "x").gen()
    a, c, d = 2, 2, 3
    L, M = (2 * a + d) * c, 2 * c * c
    assert (2 * c - 1) * (a + c) < p and (6 * M + 1) * L + M * d < p
    for name, alpha, beta in [
        ("Legendre", K(-41), K(42)),
        ("mixed", K(-41), w),
        ("conjugate", w, w**p),
        ("opposite", w, -w),
        ("repeated", w, w),
    ]:
        coeff = [K.one()]
        for j in range(1, p):
            coeff.append(coeff[-1] * (alpha + j - 1) * (beta + j - 1) / K(j * j))
        H = x.parent()(coeff)
        V = H.derivative()
        top = -(alpha - 1) * (beta - 1) * coeff[-1]
        assert (top == 0) == (name in ("Legendre", "mixed"))
        B = x * (1 - (1 + alpha + beta) * x)
        assert (
            x**2 * (1 - x) * V.derivative() + B * V - alpha * beta * x * H == top * x**p
        )
        if not top:
            assert H.degree() - H.gcd(V).degree() > 2 * L
        print(
            f"p={p}, {name} rank:",
            rank_check([H, V], a, c, homogeneous=(name == "mixed")),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this check.")
    chains(65537)
    second_order(1009)
