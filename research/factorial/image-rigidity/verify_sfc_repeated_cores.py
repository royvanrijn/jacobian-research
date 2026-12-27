"""Supplementary rational checks for grouping equal monomial cores."""

from fractions import Fraction as Q
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def compositions(n, r):
    if r == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for rest in compositions(n - i, r - 1):
                yield (i, *rest)


def contour(nodes, power):
    """Sum residues of x^power divided by all node factors."""
    ans = Q(0)
    for x in set(nodes):
        size = nodes.count(x)
        p = [
            comb(power, j) * x ** (power - j) if j <= power else Q(0)
            for j in range(size)
        ]
        for y in nodes:
            if x != y:
                for j in range(size):
                    p[j] = (p[j] - (p[j - 1] if j else 0)) / (x - y)
        ans += p[-1]
    return ans


def compare(cores, groups, m):
    labels = [(a, c) for a, g in zip(cores, groups, strict=True) for c in g]
    direct = Q(0)
    for counts in compositions(m, len(labels)):
        multinomial = factorial(m) // prod(map(factorial, counts))
        core_factor = prod(
            factorial(sum(k * a[i] for k, (a, c) in zip(counts, labels, strict=True)))
            for i in range(len(cores[0]))
        )
        direct += (
            multinomial
            * core_factor
            * prod(
                factorial(k) * c**k for k, (a, c) in zip(counts, labels, strict=True)
            )
        )
    grouped = Q(0)
    for totals in compositions(m, len(cores)):
        core_factor = prod(
            factorial(sum(k * v for k, v in zip(totals, row, strict=True)))
            for row in zip(*cores, strict=True)
        )
        grouped += core_factor * prod(
            contour(g, l + len(g) - 1) for g, l in zip(groups, totals, strict=True)
        )
    assert factorial(m) * grouped == direct


def check_difference(nodes, k, n):
    # Check (7) inside a contour with negative and coincident nodes.
    coeffs = [(-1) ** i * comb(k, i) for i in range(k + 1)]
    a = [Q((n + i) ** 3 + 7, 2 * n + i) for i in range(k + 1)]
    power = n + len(nodes) - 1
    lhs = sum(
        p * u * contour(nodes, power + i)
        for i, (p, u) in enumerate(zip(coeffs, a, strict=True))
    )
    rhs = Q(0)
    for j in range(k + 1):
        rhs += a[0] * sum(
            coeffs[i] * comb(i, j) * contour(nodes, power + i) for i in range(j, k + 1)
        )
        a = [a[i + 1] - a[i] for i in range(len(a) - 1)]
    assert lhs == rhs


if __name__ == "__main__":
    families = [
        ([(1, 0), (0, 2), (4, 1)], [(1, 1, -1), (2,), (-1, 2)]),
        ([(0, 1, 2), (1, 1, 1)], [(1, -1), (1,)]),
        ([(0, 0, 3), (1, 1, 1)], [(2, 2), (2, 2)]),
        ([(2, 1), (3, 0)], [(1, 2, 1), (1, -1)]),
        ([(3, 1)], [(1, 1, 1, 1, 1)]),
        ([(4, 0), (1, 3)], [(1, Q(1, 2)), (1, Q(2, 3))]),
    ]
    tested = 0
    for cores, groups in families:
        groups = [tuple(map(Q, g)) for g in groups]
        for m in range(1, 9):
            compare(cores, groups, m)
            for g in groups:
                for k in range(5):
                    check_difference(g, k, m)
                    tested += 1
    print(
        len(families) * 8,
        "moment identities and",
        tested,
        "Newton identities inside the contour",
    )
