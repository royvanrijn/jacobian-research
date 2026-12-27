"""Exact sample calculations for the linear entropy margin proof."""

from fractions import Fraction as Q
from itertools import product
from math import factorial as fac
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def scale(a):
    return prod(x**x for x in a)


def shift(a, u, t):
    if u >= 0:
        return prod(1 + Q(j, t * a) for j in range(1, u + 1))
    return prod(Q(t * a, t * a - j) for j in range(-u))


def layer(cols, counts, n, t):
    a, *others = cols
    h = sum(counts)
    exps = [sum(b) - sum(a) for b in others]
    ratios = [Q(-2, 3), Q(1, 2), Q(3, 5)]
    # q_j/q_i = exp(-(D_j-D_i)) * ratios[j] gives rational c_j/c_i.
    cr = [
        r * Q(scale(a), scale(b)) * Q(1, n) ** d
        for r, b, d in zip(ratios, others, exps, strict=True)
    ]
    left = Q(fac(t), fac(t - h) * prod(map(fac, counts)))
    left *= prod(c**k for c, k in zip(cr, counts, strict=True))
    for x, *row in zip(*cols, strict=True):
        target = x * (t - h) + sum(y * k for y, k in zip(row, counts, strict=True))
        left *= Q(fac(target), fac(t * x))
    right = prod(1 - Q(l, t) for l in range(h))
    total = 0
    for i, x in enumerate(a):
        u = sum((b[i] - x) * k for b, k in zip(others, counts, strict=True))
        if x:
            right *= shift(x, u, t)
        else:
            right *= fac(u)
            total += u
    right *= Q(t) ** (h - total) / prod(map(fac, counts))
    for r, b, d, k in zip(ratios, others, exps, counts, strict=True):
        weight = Q(prod(x**y for x, y in zip(a, b, strict=True) if x), scale(b))
        right *= (r * weight * Q(t, n) ** d) ** k
    assert left == right


def geometric(h):
    x, y, z = Q(-1, 4), Q(1, 3), Q(2, 7)
    actual = 0
    for k in range(h + 1):
        for l in range(h - k + 1):
            actual += Q(fac(k + l), fac(k) * fac(l)) * x**k * y**l * z ** (h - k - l)
    assert actual == sum((x + y) ** k * z ** (h - k) for k in range(h + 1))


def derivatives(d, u, b1, b2):
    # Direct derivatives of log(1-b2*u*z**d) - log(1-b1*u*z**d).
    a, b = b1 * u, b2 * u
    second = d * (d - 1) * (a / (1 - a) - b / (1 - b)) + d**2 * (
        a * a / (1 - a) ** 2 - b * b / (1 - b) ** 2
    )
    m1, m2 = a / (1 - a), b / (1 - b)
    assert second == d * (m1 - m2) * (d * (1 + m1 + m2) - 1)
    derivative = (
        b1 / (1 - a) - b2 / (1 - b) - d * (b1 / (1 - a) ** 2 - b2 / (1 - b) ** 2)
    )
    assert derivative == -second / (d * u)


def main():
    cols = [(0, 1, 1, 5), (1, 0, 1, 6), (1, 2, 0, 4), (2, 0, 1, 1)]
    count = 0
    for i in range(len(cols)):
        for k in product(range(4), repeat=3):
            for l in range(4):
                layer(cols[i:] + cols[:i], k, 13, 13 + l)
                count += 1
    for h in range(24):
        geometric(h)
    dc = 0
    for d, u, b1, b2 in product(
        [-171, -4, -1, 1, 8, 171],
        [Q(-1), Q(2, 3), Q(1)],
        [Q(0), Q(1, 5), Q(3, 4)],
        [Q(0), Q(1, 6)],
    ):
        derivatives(d, u, b1, b2)
        dc += 1
    a = Q(5455, 100)
    assert sum(Q(4**i, fac(i)) for i in range(13)) > a
    assert 171 * a / (a * a - 1) < Q(314, 100)
    print(
        f"{count} layers, 24 geometric sums, {dc} derivative checks and 2 degree bounds passed"
    )


if __name__ == "__main__":
    main()
