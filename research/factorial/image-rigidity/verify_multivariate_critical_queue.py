"""Rigorous real-ball bounds for the near-critical comparison, python-flint 0.9.0."""

from flint import arb, ctx
from flint import fmpq as Q

if not __debug__:
    raise RuntimeError("Run without -O")


def cells():
    for i in range(40):
        yield Q(i, 100), Q(i + 1, 100), 0
    for i in range(20, 50):
        yield Q(i, 50), Q(i + 1, 50), 1
    x = Q(1)
    while x < 32:
        yield x, x * Q(26, 25), 2
        x *= Q(26, 25)


def tree_mesh():
    x = Q(1, 10000)
    while x * 101 <= 10000:
        y = x * Q(101, 100)
        yield arb(x), arb(y)
        x = y


def bounds(cell, mesh):
    l, r, mode = cell
    a, b = arb(l), arb(r)
    lower = arb(0)
    for x, y in mesh:
        lower += (
            (-Q(501, 1000) * b * b * y * y).exp()
            * (-(-Q(998, 1000) * (a * x**4 / 2 + x**6 / 6)).expm1())
            * (1 / x - 1 / y)
        )
    lower *= Q(79, 100)
    if mode == 0:
        upper = 1 - a + Q(3, 10) * a * a
        for i in range(2000):
            t = arb(Q(2 * i + 1, 2000), Q(1, 2000)) ** 2 + arb((l + r) / 2, (r - l) / 2)
            v = (1 - t) * (Q(3, 10) * (1 + t * t) - Q(7, 10) * t)
            upper += Q(162, 100000) * max(arb(0), v.upper())
    elif mode == 1:
        upper = 1 / (a * a + 2 * a.sqrt())
    else:
        upper = a / (1 + 2 * a**3)
    return 2 * lower - upper


if __name__ == "__main__":
    ctx.prec = 96
    mesh = list(tree_mesh())
    count = 0
    for cell in cells():
        gap = bounds(cell, mesh)
        assert gap > arb("0.0002"), (cell, gap)
        count += 1
    print(count, "parameter cells,", len(mesh), "tree intervals, gap > 0.0002")
