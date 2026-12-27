"""Supplementary exact checks for mixed factorial coefficient decay (CPython 3.12)."""

from fractions import Fraction as Q
from itertools import combinations, pairwise
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def compositions(m, s):
    if s == 1:
        yield (m,)
    else:
        for i in range(m + 1):
            for rest in compositions(m - i, s - 1):
                yield (i, *rest)


def check_layers(rows, m):
    """Compare direct and layer coefficients after clearing all m-th roots."""
    r = len(rows[0])
    pure = [prod(factorial(m * row[j]) for row in rows) for j in range(r)]
    assert all(sum(a[j] for a in rows if sum(a) == a[j]) >= 2 for j in range(r))
    counts = 0
    for k in compositions(m, r):
        i = k.index(max(k))
        h = m - k[i]
        total = prod(
            factorial(sum(u * v for u, v in zip(row, k, strict=True))) for row in rows
        )
        C = factorial(m) // prod(map(factorial, k))
        Rm = Q(total**m, prod(a**j for a, j in zip(pure, k, strict=True)))
        assert Rm * C ** (2 * m) <= 1
        # The mixed/pure ratio in (9) with coefficient ratios set to one.
        layer = prod(m - j for j in range(h)) // prod(
            factorial(k[j]) for j in range(r) if j != i
        )
        ratio_m = prod(Q(a, pure[i]) ** j for a, j in zip(pure, k, strict=True))
        assert layer**m * Rm * ratio_m == Q(C * total, pure[i]) ** m
        counts += 1
    return counts


def check_core_bound(rows, m):
    r = len(rows[0])
    pure = [prod(factorial(m * row[j]) for row in rows) for j in range(r)]
    count = 0
    for k in compositions(m, r):
        i = k.index(max(k))
        total = prod(
            factorial(sum(u * v for u, v in zip(row, k, strict=True))) for row in rows
        )
        Rm = Q(total**m, prod(a**j for a, j in zip(pure, k, strict=True)))
        gap = sum(
            k[j] * Q((row[i] - row[j]) ** 2, max(row[i], row[j]))
            for row in rows
            for j in range(r)
            if max(row[i], row[j])
        ) / (4 * r * r)
        # exp(gap) >= 1 + gap. Keep the inequality rational.
        assert Rm * (1 + gap) ** m <= 1
        count += 1
    return count


def check_kernel(row, initial, t, x):
    """Check (5) at rational orders with l absorbed into x."""
    k = (t - sum(initial), *initial)
    assert min(k) >= 0
    w = [b / t for b in k]
    u = [x + t * a for a in row]
    center = x + sum(a * b for a, b in zip(row, k, strict=True))
    lhs = sum(b / y for b, y in zip(w, u, strict=True)) - 1 / center
    rhs = sum(
        k[i] * k[j] * (row[i] - row[j]) ** 2 / (u[i] * u[j] * center)
        for i, j in combinations(range(len(row)), 2)
    )
    assert lhs == rhs >= 0
    return rhs


def check_newton():
    # Test (11) with nonconstant group factors and amplitudes.
    p = [3, -5, 2, 7, -4, 1]
    sigma = [Q(1) + Q(j * (j - 1), 42) for j in range(len(p))]
    for z in [Q(1), Q(-2, 3), Q(0)]:
        for height in range(7):
            a = [Q((20 + j) ** height, 21 + j) for j in range(len(p))]
            left = sum(p[j] * sigma[j] * z**j * a[j] for j in range(len(p)))
            right = Q()
            for h in range(len(p)):
                right += a[0] * sum(
                    p[j] * sigma[j] * comb(j, h) * z**j for j in range(h, len(p))
                )
                a = [v - u for u, v in pairwise(a)]
            assert left == right


def main():
    rows = [
        (2, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 3, 0),
        (0, 0, 0, 2),
        (2, 1, 3, 6),
        (0, 4, 0, 1),
        (3, 3, 3, 3),
    ]
    layers = sum(check_layers(rows, m) for m in range(1, 11))
    kernels = 0
    for row in rows + [(0, 10**9, 12, 8)]:
        for k in compositions(4, 3):
            for x in [Q(1), Q(9, 7), Q(100001)]:
                ref = check_kernel(row, k, Q(8), x)
                for t in (Q(198, 25), Q(202, 25)):
                    value = check_kernel(row, k, t, x)
                    assert abs(value - ref) <= ref / 5
                    kernels += 1
    cores = sum(check_core_bound(rows[-3:], m) for m in range(1, 11))
    check_newton()
    print(
        f"{layers} compositions, {cores} core bounds, {kernels} kernel comparisons, 21 Newton identities"
    )


if __name__ == "__main__":
    main()
