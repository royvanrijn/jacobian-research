"""Supplementary rational checks for log-concave division, CPython 3.12 and python-flint 0.9.0."""

from math import prod

from flint import fmpq as Q
from flint import fmpq_mat as Matrix
from flint import fmpq_poly as Polynomial

if not __debug__:
    raise RuntimeError("Run without -O")


def moments(rows, m):
    # Include the private row and the binomial coefficient explicitly.
    p = [Q(1)]
    for i in range(m):
        ratio = Q(m - i, i + 1)
        for a, b in [(1, 0), *rows]:
            t = a * (m - i) + b * i
            if a < b:
                ratio *= prod(range(t + 1, t + b - a + 1))
            else:
                ratio /= prod(range(t + b - a + 1, t + 1))
        p.append(p[-1] * ratio)
    assert all(x > 0 for x in p)
    assert all(y * y >= x * z for x, y, z in zip(p, p[1:], p[2:]))
    return p


def quotient(a, b):
    v = []
    for i, x in enumerate(a):
        v.append(x - sum(b[i - j] * v[j] for j in range(max(0, i + 1 - len(b)), i)))
    return v


def diagonal(v):
    return Matrix(
        [[x if i == j else 0 for j in range(len(v))] for i, x in enumerate(v)]
    )


def mixed_matrix(rows, p, u):
    n = len(p) - 1
    m = n + 1
    grid = range(n + 1)
    C = min(Q(m * a + 1, b - a) for a, b in rows if a < b)
    assert C > n
    V = Matrix(
        [
            [prod(Q(i - t) / (C - 1 + i - t) for t in range(j)) for i in grid]
            for j in grid
        ]
    )
    W = Matrix([[j if j == i else C if j < i else 0 for i in grid] for j in grid])
    assert W * V == V * diagonal(list(grid))
    inverse = V.inv()
    F = V * diagonal([p[i] / u[i] for i in grid]) * inverse
    G = V * diagonal([(i + 1) * u[i + 1] / u[i] / (C + i) for i in grid]) * inverse
    assert min(F.entries()) >= 0 and min(G.entries()) >= 0
    S = Matrix([[int(j == i + 1) for i in grid] for j in grid])
    col = Matrix([[int(i == 0)] for i in grid])
    for t in quotient(p, u):
        assert (F * col)[0, 0] == t
        col = S * G * col


def check(rows, n):
    assert sum(Q((a - b) ** 2, b) for a, b in rows) <= 1
    p, u = moments(rows, n), moments(rows, n + 1)
    assert Polynomial(p).gcd(Polynomial(u)).degree() == 0
    if all(b > a for a, b in rows):
        v = quotient(u, p)
        assert v[-1] > 0 and min(v[2:]) >= 0
    else:
        assert sum(a - b for a, b in rows) >= 0
        assert min(quotient(p, u)) >= 0
        if any(b > a for a, b in rows):
            mixed_matrix(rows, p, u)


def profiles():
    yield []
    for k in range(1, 7):
        yield [(2 * k - 1, 2 * k), (2 * k + 1, 2 * k)] * k
        yield [(k + 1, k)] * k
        yield [(k, k + 1)] * (k + 1)
    for d in range(2, 7):
        yield [(d * d + d, d * d)]
        yield [(d * d - d, d * d)]
        yield [(2 * d * d - d, 2 * d * d), (2 * d * d + d, 2 * d * d)]
    yield [(9, 7), (4, 5)]
    yield [(16, 13), (20, 21), (100, 101)]


if __name__ == "__main__":
    count = 0
    for rows in profiles():
        for n in (2, 3, 7, 14, 21):
            check(rows, n)
            count += 1
    print(count, "examples passed")
    rows = [(4, 5), (4, 5), (4, 3)]
    p, u = moments(rows, 14), moments(rows, 15)
    assert quotient(p, u)[1] == Q(-3359, 840)
    assert quotient(u, p)[11] < 0
    assert Polynomial(p).gcd(Polynomial(u)).degree() == 0
    print("Both sign tests fail on the mixed control, whose gcd is one.")
