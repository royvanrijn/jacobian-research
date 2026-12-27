"""Rational checks for the four private variable proof."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def scale(a):
    return prod(i**i for i in a)


def shift(a, u, n):
    if u >= 0:
        return prod(1 + Q(j, a * n) for j in range(1, u + 1))
    return prod(Q(a * n, a * n - j) for j in range(-u))


def layer(a, b, c, k, l, n):
    assert sum(a) == sum(b) == sum(c)
    rows = list(zip(a, b, c, strict=True))
    offsets = [k * (y - x) + l * (z - x) for x, y, z in rows]
    shifts = list(zip(a, offsets, strict=True))
    lhs = Q(scale(a) ** (k + l), scale(b) ** k * scale(c) ** l) * prod(
        Q(factorial(n * x + u), factorial(n * x)) for x, u in shifts
    )
    rhs = prod(Q(factorial(u), n**u) if x == 0 else shift(x, u, n) for x, u in shifts)
    for col, h in [(b, k), (c, l)]:
        rhs *= Q(prod(x**y for x, y in zip(a, col, strict=True) if x), scale(col)) ** h
    assert lhs == rhs


def eliminations(x, y):
    # Weight variables replaced by two formal basis vectors.
    for b, c in [(1, 0), (0, 1)]:
        first = b * x - c * y
        second = b * (x**2 - Q(1, 2)) + c * (y**2 - Q(1, 2))
        assert second - (x - y) * first == (b + c) * (x * y - Q(1, 2))
    if y != 0:
        x = 1 / (2 * y)
        assert x * y == Q(1, 2) and y / x == 2 * y * y


def interpolate(nodes):
    # Use a rational unit instead of exp, match unit * P to w modulo
    # the entire node polynomial, then check both first differences.
    r = Q(5)

    def modulus(x):
        return prod(x - u for u in nodes)

    def p(x):
        return (x + r * modulus(x) / modulus(-r)) / (x + r)

    for x, y in [nodes[:2], nodes[2:]]:
        if x == y:
            derivative = sum(
                prod(x - u for j, u in enumerate(nodes) if j != i) for i in range(4)
            )
            assert 1 + r * derivative / modulus(-r) == 1
        else:
            assert ((x + r) * p(x) - (y + r) * p(y)) / (x - y) == 1


def main():
    cols = [(0, 0, 6), (0, 3, 3), (1, 3, 2), (4, 1, 1)]
    count = 0
    for a, b, c in product(cols, repeat=3):
        if a == b or a == c:
            continue
        for k, l in product(range(4), repeat=2):
            for n in [8, 17]:
                layer(a, b, c, k, l, n)
                count += 1
    grid = [Q(-2), Q(0), Q(1, 2), Q(7, 3)]
    for x, y in product(grid, repeat=2):
        eliminations(x, y)
    for nodes in product(grid, repeat=4):
        interpolate(nodes)
    print(
        f"{count} shifted factorials, {len(grid) ** 2} eliminations, {len(grid) ** 4} interpolation checks passed"
    )


if __name__ == "__main__":
    main()
