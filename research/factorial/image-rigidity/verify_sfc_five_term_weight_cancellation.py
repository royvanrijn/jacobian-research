"""Exact weight cancellation and the first coefficient of the logarithm.

Represent x + y sqrt(-3) by (x,y) with rational components.
"""

from flint import fmpq as Q

if not __debug__:
    raise RuntimeError("Run without -O")


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(a, c):
    return a[0] * c, a[1] * c


def mul(a, b):
    return a[0] * b[0] - 3 * a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def norm(a):
    return a[0] ** 2 + 3 * a[1] ** 2


def div(a, b):
    return scale(mul(a, (b[0], -b[1])), 1 / norm(b))


one = Q(1), Q(0)
zero = Q(0), Q(0)
cores = [(2000, 1000), (1000, 2000), (1999, 1001), (1998, 1002), (1001, 1999)]


def b(i, j):
    (a, c), (x, y) = cores[i], cores[j]
    return Q(a, x) ** x * Q(c, y) ** y


def base(j):
    if j < 2:
        return one
    g = scale((Q(1), Q(1)), Q(1, 8) if j == 4 else Q(1))
    return div(add(one, scale(g, -1)), add((b(1, j), Q(0)), scale(g, -b(0, j))))


def data(i, q):
    product = one
    means = {}
    for j in range(len(cores)):
        if j == i:
            continue
        z = scale(div(q[j], q[i]), b(i, j))
        assert norm(z) < 1
        factor = add(one, scale(z, -1))
        product = div(product, factor)
        means[j] = div(z, factor)
    correction = (Q(1, 12) * sum(Q(1, a) for a in cores[i]), Q(0))
    for k, a in enumerate(cores[i]):
        mean = variance = zero
        for j, m in means.items():
            d = cores[j][k] - a
            mean = add(mean, scale(m, d))
            variance = add(variance, scale(mul(m, add(one, m)), d * d))
        correction = add(
            correction, scale(add(variance, add(mean, mul(mean, mean))), Q(1, 2 * a))
        )
    return product, correction


if __name__ == "__main__":
    q = [base(j) for j in range(5)]
    assert all(norm(z) < 1 for z in q[2:])
    w, u = data(0, q)
    v, t = data(1, q)
    assert w != zero and add(w, v) == zero
    delta = add(u, scale(t, -1))
    assert Q(-17, 1000) < delta[0] < Q(-15, 1000)
    assert Q(12, 1000) < delta[1] < Q(13, 1000)
    print(
        "Real difference in (-17/1000,-15/1000), sqrt(-3) coefficient in (12/1000,13/1000)."
    )
    print("The limiting weights cancel exactly.")
