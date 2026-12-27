"""Supplementary rational checks for MULTIVARIATE_SPLIT_FACTORIAL_SHIFTS.md.

Rows below are actual shared exponent pairs. A private (1,0) is implicit.
No finite sample is used to infer the all-order sign bounds.
"""

from math import comb, factorial, prod

from flint import fmpq as Q, fmpq_poly as Poly

from verify_multivariate_private_newton_descent import (
    ONE, W, divide, factors, leibniz, require, shifted,
)


def factorial_moment(rows, n):
    def coefficient(k):
        return (
            comb(n, k) * factorial(n - k)
            * prod(factorial(n * a + (b - a) * k) for a, b in rows)
        )

    base = coefficient(0)
    return Poly([Q(coefficient(k), base) for k in range(n + 1)])


def endpoints(rows, n):
    v = factorial_moment(rows, n)
    u = factorial_moment(rows, n + 1)
    require(v.gcd(u).degree() == 0, (rows, n, "gcd"))
    return v, u


def newton(g, selected):
    c = g[selected[0]][0]
    require(c >= 2 and len(selected) >= 2, "anchors")
    d = prod((W + u + i for u, q, _ in g for i in range(q)), start=ONE)
    base = prod((W + u for u, _, _ in g), start=ONE)
    indices = sorted(range(len(g)), key=lambda i: -g[i][1])
    f = d
    j = count = 0
    while f:
        require((shifted(d, g, j) - f).degree() <= 0, "shifted nodes")
        order = indices.copy()
        if j:
            order.remove(selected[0])
            order.insert(0, selected[0])
        basis, remainder, quotient = ONE, Poly(), f
        for h, i in enumerate(order):
            x = -g[i][0]
            coefficient = quotient(x)
            if j == 0 or h > 0:
                require(coefficient >= 0, (g, j, h))
                count += 1
            if j and h:
                check = leibniz(g, j, order[:h + 1], selected)
                require(check == coefficient, "product rule")
            remainder += coefficient * basis
            basis *= W - x
            quotient = divide(quotient, [x])
        original = f
        f = W * quotient(W - 1)
        require(f(0) == 0 and remainder + base * (f(W + 1) // (W + 1))
                == original,
                "Newton division")
        j += 1
    return d, count


def increasing(rows, n, theta=None):
    v, u = endpoints(rows, n)
    ad = [(a, b - a) for a, b in rows]
    scale = prod(d**d for a, d in ad)
    initial = factors(ad, n)
    bound = theta if theta is not None else Q(1)
    selected = sorted(
        [i for i, (_, t, rho) in enumerate(initial) if t == 0 and rho <= bound],
        key=lambda i: -initial[i][0],
    )
    r = len(selected)
    if theta is None:
        require(sum(t >= 3 for _, t, _ in initial) <= 2 * (r - 1), "count")
    else:
        cap = 14 * theta + 2
        require(max(initial[i][2] for i in selected) == theta, "segment")
        require(cap * sum(((t + 1) // 2 - 1) / (x - cap)
                          for x, t, _ in factors(ad, 14) if t >= 3)
                <= r - 1, "weighted bound")

    def series(g):
        p = [Q(1)]
        for k in range(n + 1):
            p.append(p[-1] * scale * prod(x + k for x, _, _ in g) / (k + 1))
        return p

    p = series(initial)
    for k in range(n + 1):
        first = prod(Q(n * a + l + d * k, n * a + l)
                     for a, d in ad for l in range(1, min(a, d) + 1))
        require(v[k] * first == p[k], "initial step")
    count = 0
    for late in (False, True):
        g = [(x + (t // 2 if late else 0), (t + int(late)) // 2, rho)
             for x, t, rho in initial]
        require(p == series(g), "halfway recurrence")
        d, checks = newton(g, selected)
        count += checks
        p = [a * d(k) / d(0) for k, a in enumerate(p)]
        require(p == series([(x + q, 0, rho) for x, q, rho in g]), "shift")
    require(Poly(p) == u, "upper endpoint")
    return count


def mixed(d, dec, n, outside=False):
    m = n + 1
    v, u = endpoints([(1, 1 + d)] + dec, n)
    gaps = [a - b for a, b in dec]
    ratios = [Q(a - b, a) for a, b in dec]
    h = max(ratios)
    p = ratios.index(h)
    x = sum(e * r for e, r in zip(gaps, ratios))
    require((x + (2 if d == 1 else 1) * h >= d) != outside, "mixed bound")
    capacity = sum(gaps) + 1
    eta = [int(i == p) for i in range(len(dec))]
    targets = [b - t for (_, b), t in zip(dec, eta)]
    steps = [[min(e, max(0, b - j * e)) for b, e in zip(targets, gaps)]
             for j in range(2)]
    for i, b in enumerate(targets):
        extra = b - sum(s[i] for s in steps)
        for s in steps:
            take = min(capacity - sum(s), extra)
            s[i] += take
            extra -= take
        require(extra == 0, "capacity")
    shapes = [n * a for a, _ in dec]
    c = [v[k] for k in range(n + 1)]
    for s in steps:
        spare = sorted(Q(a + l, e) for a, e, r in zip(shapes, gaps, s)
                       for l in range(r + 1, e + 1))
        excess = sorted(Q(a + l, e) for a, e, r in zip(shapes, gaps, s)
                        for l in range(e + 1, r + 1))
        require(len(excess) <= len(spare) + 1 and
                all(i <= j for i, j in zip(spare, excess)), "matching")
        for k in range(n + 1):
            c[k] *= prod((Q(a + l - k * e, a + l)
                          for a, e, r in zip(shapes, gaps, s)
                          for l in range(1, r + 1)), start=Q(1))
        shapes = [a + r for a, r in zip(shapes, s)]
    lam, rho = Q(d, m), h / m
    g = Q(prod(n + l for l in range(1, d + 1)),
          prod(a + l for a, e in zip(shapes, gaps) for l in range(1, e + 1)))
    for k in range(1, n + 1):
        b = prod(Q(a + l - e * k, a + l)
                 for a, e in zip(shapes, gaps) for l in range(1, e + 1))
        require(c[k] * b * (1 + lam * k) * (1 - rho * k) == u[k], "multiplier")
        j = (1 / b - 1) / k
        if k == 1:
            a0 = j + rho - lam + lam * rho
            require((a0 + (rho if d == 1 else 0) > 0) != outside, "last sign")
        inc = prod(1 + Q(d * (k - 1), n + l) for l in range(1, d + 1))
        kernel = g * inc * (j + rho - lam + lam * rho * k)
        require(c[k] - u[k] == c[k - 1] * kernel, "mixed identity")


if __name__ == "__main__":
    cases = [
        ([(1, 2)] * 2 + [(h, h + 1), (k, k + 1)], None)
        for h, k in [(4, 5), (7, 11), (16, 29), (29, 29), (37, 61)]
    ] + [
        ([(1, 3), (2, 3), (5, 6), (19, 20), (32, 33)], Q(1, 2)),
        ([(1, 3), (31, 33), (17, 18)], Q(1, 2)),
        ([(1, 2)] * 3 + [(7, 9), (8, 10), (6, 8)], None),
        ([(1, 3), (13, 17), (9, 12)], None),
        ([(1, 3), (7, 9), (10, 13)], None),
    ]
    orders = (14, 23, 40)
    signs = sum(increasing(rows, n, theta) for rows, theta in cases for n in orders)
    lists = [(1, [(h, h - 2)]) for h in range(3, 9)]
    lists += [(1, [(j + 1, j), (k + 1, k)]) for j in range(1, 4)
              for k in range(j, 8 - j) if Q(3, j + 1) + Q(1, k + 1) >= 1]
    lists += [(2, [(4, 1), (3, 2)]), (1, [(2, 1), (2, 1), (8, 7)]),
              (2, [(3, 1), (8, 6)])]
    for n in (2, 14, 24, 41):
        for d, dec in lists:
            mixed(d, dec, n)
    mixed(1, [(9, 7)], 41, outside=True)
    print(f"{len(cases) * len(orders)} increasing checks, {signs} Newton signs")
    print(f"{len(lists) * 4} mixed checks and one failed sign with coprime moments")
