"""Supplementary exact checks of logarithmic moment paths, python-flint 0.9.0."""

from math import comb, factorial, prod

from flint import fmpq as Q
from flint import fmpq_poly as Polynomial

if not __debug__:
    raise RuntimeError("Run without -O")


def moments(rows, n):
    def coefficient(i):
        return comb(n, i) * prod(
            factorial(a * (n - i) + b * i) for a, b in [(1, 0), *rows]
        )

    c = coefficient(0)
    return [Q(coefficient(i), c) for i in range(n + 1)]


def divide(p, q):
    assert q[0] == 1
    v = []
    for i, x in enumerate(p):
        v.append(x - sum(a * b for a, b in zip(q[1:], reversed(v))))
    return v


def paths(rows, u):
    v = [Q(1)]
    for _ in range(u):
        for a, b in rows:
            d = abs(a - b)
            for t in range(1, d + 1) if b > a else range(d):
                if b > a:
                    v = [
                        (u * a + d * i + t) * x + d * y
                        for i, (x, y) in enumerate(zip(v, v[1:] + [Q(0)]))
                    ]
                else:
                    # Solve the upper bidiagonal system from the last row up.
                    y = Q(0)
                    for i in reversed(range(len(v))):
                        y = (v[i] + d * y) / (u * a - d * i - t)
                        v[i] = y
        yield v[0]
        v.insert(0, Q(0))


def logarithm(rows, p, m):
    j = len(p) - 1
    k = divide([i * x for i, x in enumerate(p) if i] + [Q(0)] * (m - j), p)
    assert k[:j] == list(paths(rows, j))
    assert min(k[:j]) >= 0
    return k


def check(rows, n):
    m = n + 1
    rho = Q(m, n)
    D = sum(b - a for a, b in rows)
    Y = sum(Q((b - a) ** 2, b) for a, b in rows)
    p = moments(rows, n)
    q = moments(rows, m)
    l = logarithm(rows, p, m)
    r = logarithm(rows, q, m)
    assert l[-1] < 0 <= r[-1]
    for i, (s, t) in enumerate(zip(l[:-1], r[:-1]), 1):
        assert t <= s * rho ** (1 + (D - 1) * i)
        if D > 0 and Y <= 1:
            assert t >= s * rho ** (1 + (D - 2) * i)
    if Y <= 1:
        for a in (p, q):
            assert all(y * y >= x * z for x, y, z in zip(a, a[1:], a[2:]))
        if D <= 0:
            assert min(divide(p, q)) >= 0
        if D >= 2:
            v = divide(q, p)
            assert min(v) >= 0 and v[-1] > 0
    assert Polynomial(p).gcd(Polynomial(q)).degree() == 0


def profiles():
    yield []
    yield [(2, 1)]
    yield [(1, 2), (4, 5), (5, 4)]
    yield [(4, 5), (4, 5), (4, 3)]
    yield [(1, 5), (5, 1)]
    yield [(1, 6), (4, 3)]
    for h in range(1, 6):
        b = 2 * h + 2
        for k in (0, 1, 2):
            yield [(b - 1, b)] * (h + k) + [(b + 1, b)] * h
        for d in (2, 3, 5):
            c = d * d + 2 * h
            yield [(c - d, c)] + [(c - 1, c), (c + 1, c)] * h
            yield [(c + d, c)] + [(c - 1, c), (c + 1, c)] * h


def homogeneous(rows, n):
    m = n + 1
    assert sum(b - a for a, b in rows) == 1
    assert sum(Q((a - b) ** 2, b) for a, b in rows) <= 1
    p, q = moments(rows, n), moments(rows, m)
    l, r = logarithm(rows, p, m), logarithm(rows, q, m)
    g = Polynomial([1])
    for a, b in rows:
        d = abs(a - b)
        if b > a:
            g = (g * Polynomial([a, d]) ** d).truncate(n)
        else:
            denominator = Polynomial([a, -d]) ** d
            inverse = divide(
                [Q(1)] + [Q(0)] * (n - 1), [x / denominator[0] for x in denominator]
            )
            g = (g * Polynomial(inverse)).truncate(n) / denominator[0]
    # At inverse order zero the within-block matrix is g(S transpose).
    vector = [Q(1)]
    direct = bound = Q(0)
    for i, (x, y) in enumerate(zip(l[:-1], r[:-1]), 1):
        vector = [
            sum(value * g[j] for j, value in enumerate(vector[k:])) for k in range(i)
        ]
        tree = vector[0]
        vector.insert(0, Q(0))
        rx, ry = x - n * tree, y - m * tree
        assert rx >= ry >= 0
        direct += p[m - i] * (x / n - abs(y - x))
        bound += p[m - i] * (ry - Q(n - 1, n) * rx)
        assert direct >= bound >= 0
    assert bound > 0
    c = (r[-1] - l[-1]) / m
    z = [Q(1)]
    for i in range(1, m + 1):
        z.append(
            sum(abs(y - x) * h for x, y, h in zip(l[:-1], r[:-1], reversed(z))) / i
        )
    assert sum((i - 1) * p[m - i] * z[i] for i in range(2, m + 1)) < c
    assert Polynomial(p).gcd(Polynomial(q)).degree() == 0


def equal_examples():
    yield [(4, 5), (4, 5), (4, 3)]
    yield [(1, 2), (4, 5), (5, 4)]
    yield [(50, 51), (50, 51), (3, 2)]
    yield [(8, 10), (5, 4)]
    yield [(15, 18), (10, 8)]
    yield [(3, 4), (3, 4), (3, 2)]
    for h in range(1, 7):
        b = 2 * h + 1
        yield [(b - 1, b)] * (h + 1) + [(b + 1, b)] * h


if __name__ == "__main__":
    count = 0
    for rows in profiles():
        for n in (1, 2, 7, 14, 21):
            check(rows, n)
            count += 1
    print(count, "rational checks passed")
    rows = [(4, 5), (4, 5), (4, 3)]
    p, q = moments(rows, 14), moments(rows, 15)
    assert divide(p, q)[1] < 0 and divide(q, p)[11] < 0
    print("Both ordinary sign tests fail on the mixed equal-degree control.")
    count = 0
    for rows in equal_examples():
        for n in (2, 14, 27, 42):
            homogeneous(rows, n)
            count += 1
    print(count, "equal-degree checks of (9), (10) and (11) passed")
