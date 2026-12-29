"""Proposition 5. Exact dimension arithmetic only, with SymPy 1.14.0."""
from functools import cache
from math import comb

from sympy import Poly, expand, prod, symbols

x, u = symbols("x u")


@cache
def rational(k, swap=False):
    """M_k or T_k, including the no-bridge convention at k = 0."""
    if k <= 1:
        return 1
    return expand(
        (1+x)*rational(k-1, swap)
        + x*sum(comb(k-int(swap), j)*rational(j-1)*rational(k-j, swap)
                for j in range(2, k))
    )


@cache
def blocks(n, k):
    """Tree weights of partitions into k blocks, by block of label 1."""
    if n == 0:
        return int(k == 0)
    if k == 0:
        return 0
    return expand(sum(comb(n-1, i-1)*rational(i-1)*blocks(n-i, k-1)
                      for i in range(1, n-k+2)))


@cache
def configurations(n, punctured):
    z = x + u if punctured else 1 + x + u
    return Poly(sum(blocks(n, k)*prod(z-i for i in range(k))
                    for k in range(n+1)), u)


def invariant(n, moments, punctured=False):
    poly = configurations(n, punctured)
    assert poly.degree() < 2*len(moments)
    return expand(sum(mult*x**j*poly.nth(2*j) for j, mult in enumerate(moments)))


def moments(rank):
    """Count dominant walks returning to zero after 0, 2, 4 and 6 steps."""
    origin = (0,)*rank
    walks = {origin: 1}
    values = [1]
    for step in range(1, 7):
        following = {}
        for point, count in walks.items():
            for i in range(rank):
                for sign in (-1, 1):
                    q = point[:i] + (point[i]+sign,) + point[i+1:]
                    if q[-1] >= 0 and all(a >= b for a, b in zip(q, q[1:])):
                        following[q] = following.get(q, 0) + count
        walks = following
        if step % 2 == 0:
            values.append(walks[origin])
    return values


def coefficients(poly, degree):
    p = Poly(expand(poly), x)
    assert p.degree() <= degree and p.domain.is_ZZ
    return tuple(int(p.nth(i)) for i in range(degree+1))


def check():
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks.")
    e, p = moments(1), moments(2)
    o = [sum(comb(2*j, 2*i)*e[i]*e[j-i] for i in range(j+1)) for j in range(4)]
    assert (e, p, o) == ([1, 1, 2, 5], [1, 1, 3, 14], [1, 2, 10, 70])
    z = [invariant(n, e, punctured=True) for n in range(8)]
    # CLS Table 1 through six marks and the row computed in Proposition 5.
    expected = [
        (1, 1),
        (1, 2, 1),
        (1, 5, 5, 1),
        (1, 11, 24, 11, 1),
        (1, 23, 101, 101, 23, 1),
        (1, 47, 384, 769, 384, 47, 1),
        (1, 95, 1362, 4981, 4981, 1362, 95, 1),
        (1, 191, 4610, 28606, 52330, 28606, 4610, 191, 1),
    ]
    for n, row in enumerate(expected):
        a = invariant(n, p)
        h = (invariant(n, o) + invariant(n, [1, 0, 0, 0]))/2
        ordered = sum(comb(n, i)*comb(n-i, j)*z[i]*z[j]*rational(n-i-j)
                      for i in range(n+1) for j in range(n-i+1))
        trace = rational(n, swap=True)
        b = expand((ordered+trace)/2-h)
        boundary = coefficients(b, n+1)
        assert boundary == boundary[::-1] and min(boundary) >= 0
        actual = coefficients((1+x)*a+b, n+1)
        assert actual == row, (n, actual)
        print(n, actual)
        if n == 7:
            for name, poly, first in [
                ("a", a, (1, 127, 1969, 7275, 7275)),
                ("h", h, (1, 127, 2039, 8052, 8052)),
                ("ordered", ordered, (1, 275, 8082, 52763, 90640)),
                ("trace", trace, (1, 105, 1024, 2065, 1024)),
            ]:
                values = coefficients(poly, n)
                assert values[:5] == first
                print(name, values)
            assert coefficients(rational(n), n)[4] == 3292
            assert coefficients(a+b, n)[4] == 45055 and boundary[4] == 37780


if __name__ == "__main__":
    check()
