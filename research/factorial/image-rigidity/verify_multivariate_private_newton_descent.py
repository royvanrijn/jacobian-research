"""Supplementary exact tests for MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md.

Each input row is (a, d), with d the positive difference b-a.
The proof of the all-order inequalities does not depend on these tests.
"""

from itertools import product
from math import comb, factorial, prod

from flint import fmpq as Q, fmpq_poly as Poly

W = Poly([0, 1])
ONE = Poly([1])


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def divide(poly, nodes):
    for x in nodes:
        poly = (poly - poly(x)) // (W - x)
    return poly


def factorial_poly(rows, m):
    def coefficient(k):
        return (
            comb(m, k)
            * factorial(m - k)
            * prod(factorial(m * a + k * d) for a, d in rows)
        )

    base = coefficient(0)
    return Poly([Q(coefficient(k), base) for k in range(m + 1)])


def factors(rows, n):
    return [
        (Q(n * a + min(a, d) + l, d), max(0, (a - l) // d), Q(a, d))
        for a, d in rows
        for l in range(1, d + 1)
    ]


def select(rows, n, alternative):
    g = factors(rows, n)
    if alternative:
        for theta in sorted({rho for _, q, rho in g if q == 0}):
            r = sum(q == 0 and rho <= theta for _, q, rho in g)
            cap = 14 * theta + 2
            large = [(u, q) for u, q, _ in factors(rows, 14) if q >= 2]
            if r < 2 or any(u <= cap for u, _ in large):
                continue
            if cap * sum((q - 1) / (u - cap) for u, q in large) <= r - 1:
                return theta
        return None
    r = sum(rho <= 1 for _, _, rho in g)
    return Q(1) if r > sum(q >= 2 for _, q, _ in g) else None


def shifted(poly, g, j):
    # Evaluate (4) before removing the constant ambiguity.
    f = poly(W - j) * prod((W - i for i in range(j)), start=ONE)
    return divide(f, (i - u for i in range(1, j + 1) for u, _, _ in g))


def leibniz(g, j, prefix, selected):
    # Reconstruct the coefficient after cancellation from the product rule.
    c = g[selected[0]][0]
    terms = []
    rest = []
    xnodes = [j - c]
    for i, (u, q, _) in enumerate(g):
        delta = int(i in prefix)
        if i in selected:
            if i != selected[0]:
                xnodes.extend(k - u for k in range(1, j + 1))
                if delta:
                    rest.append(-u)
        else:
            rest.extend(k - u for k in range(1 - delta, j - q + 1))
            terms.extend(u + k for k in range(delta, q - j))
    require(all(v > c for v in terms), "factor normalization")
    require(all(t + v >= 0 for t in rest for v in terms), "remaining nodes")
    f = prod((W + v for v in terms), start=ONE)
    f = divide(f, rest + xnodes[:-1])
    val = Q(0)
    falling = Q(1)
    for k in range(j + 1):
        val += (-1) ** k * comb(j, k) * falling * f(xnodes[-1])
        f = divide(f, [k - c])
        falling *= c - k
    return val


def check(rows, n, theta):
    g = factors(rows, n)
    selected = sorted(
        [i for i, (_, q, rho) in enumerate(g) if not q and rho <= theta],
        key=lambda i: -g[i][0],
    )
    require(len(selected) >= 2, rows)
    d = prod((W + u + i for u, q, _ in g for i in range(q)), start=ONE)
    base = prod((W + u for u, _, _ in g), start=ONE)
    scale = prod(b**b for _, b in rows)
    u = factorial_poly(rows, n + 1)
    lower = factorial_poly(rows, n)
    require(u.gcd(lower).degree() == 0, "factorial gcd")
    a = Q(1)
    for k in range(n + 2):
        require(a * d(k) == u[k] * d(0), "upper multiplier")
        if k <= n:
            ratio = prod(
                Q(n * h + l, n * h + l + k * b)
                for h, b in rows
                for l in range(1, min(h, b) + 1)
            )
            require(a * ratio == lower[k], "lower multiplier")
        a *= scale * base(k) / (k + 1)

    indices = sorted(range(len(g)), key=lambda i: -g[i][1])
    f = d
    j = count = 0
    while f:
        require((shifted(d, g, j) - f).degree() <= 0, "shifted nodes")
        order = indices.copy()
        if j:
            order.remove(selected[0])
            order.insert(0, selected[0])
        remainder = Poly()
        basis = ONE
        quotient = f
        for h, i in enumerate(order):
            x = -g[i][0]
            coefficient = quotient(x)
            if j == 0 or h > 0:
                require(coefficient >= 0, (rows, n, j, h))
                count += 1
            if j and h:
                val = leibniz(g, j, order[: h + 1], selected)
                require(val == coefficient, ("Leibniz", rows, n, j, h))
            remainder += coefficient * basis
            basis *= W - x
            quotient = divide(quotient, [x])
        nxt = W * quotient(W - 1)
        require(
            f == remainder + base * ((nxt(W + 1) - nxt(0)) // (W + 1)),
            "division identity",
        )
        f = nxt
        j += 1
    return count


if __name__ == "__main__":
    cases = [[(1, 1), (1, 1), (h, 1)] for h in (3, 5, 11, 37, 83)]
    cases += [
        [(1, 1)] * 3 + [(21, 1), (57, 1)],
        [(1, 3), (57, 2)],
        [(1, 2), (31, 1), (4, 2)],
        [(1, 2), (5, 2), (4, 2)],
        [(2, 3), (14, 3), (2, 2)],
        [(5, 4), (29, 1)],
        [(1, 1), (3, 2), (5, 4), (17, 1)],
        [(5, 4), (8, 3), (3, 2)],
        [(1, 3), (4, 3), (6, 4), (12, 4)],
        [(1, 1), (1, 2), (4, 2), (4, 3), (33, 2)],
    ]
    total = checks = 0
    for rows, n, alt in product(cases, (14, 15, 41), (False, True)):
        bound = select(rows, n, alt)
        if bound is not None:
            checks += check(rows, n, bound)
            total += 1
    example = [(1, 1), (8, 1)]
    require(all(select(example, 14, alt) is None for alt in (True, False)), "domain")
    g = factors(example, 14)
    d = prod((W + 114 + i for i in range(7)), start=ONE)
    require(divide(shifted(d, g, 2), [-16])(-114) == -8653680, "negative witness")
    require((total, checks) == (66, 1794), "test coverage")
    print("PASS", total, "profile/order/test cases,", checks, "Newton signs and witness")
