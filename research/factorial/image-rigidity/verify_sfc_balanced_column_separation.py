"""Rational sample checks for separation of balanced factorial columns."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def distance(a, b):
    return Q((a - b) ** 2, max(a, b)) if a != b else Q(0)


def exponential_upper(x):
    # e^x <= (1-x/N)^(-N) by the tangent bound for log.
    n = ceil(32 * x) + 1
    return (1 - x / n) ** (-n)


def row(entries, counts):
    m = sum(counts)
    if not m:
        return
    total = sum(x * k for x, k in zip(entries, counts, strict=True))
    inverse = Q(
        prod(factorial(m * x) ** k for x, k in zip(entries, counts, strict=True)),
        factorial(total) ** m,
    )
    bound = (
        sum(
            counts[j] * counts[l] * distance(entries[j], entries[l])
            for j, l in combinations(range(len(counts)), 2)
        )
        / 16
    )
    assert inverse >= exponential_upper(bound)


def blocks(s, big):
    return [
        tuple(int(i != j) for j in range(s))
        + tuple(big if i == j else 1 for j in range(s))
        for i in range(s)
    ]


def check_blocks(s, big):
    cols = blocks(s, big)
    assert all(sum(x > 0 for x in row) >= 2 for row in zip(*cols, strict=True))
    assert len({tuple(sorted(c)) for c in cols}) == 1
    g = 2 + 2 * Q((big - 1) ** 2, big)
    for a, b in combinations(cols, 2):
        assert sum(y for x, y in zip(a, b, strict=True) if not x) == 1
        assert sum(distance(x, y) for x, y in zip(a, b, strict=True)) == g
    return cols, g


def mixed(counts):
    m = sum(counts)
    h = m - max(counts)
    cols, g = check_blocks(len(counts), 3)
    pure = prod(factorial(m * x) for x in cols[0])
    actual = prod(
        factorial(sum(k * x for k, x in zip(counts, row, strict=True)))
        for row in zip(*cols, strict=True)
    )
    assert Q(pure, actual) >= exponential_upper(g * h / 32)


def compositions(n, r):
    if r == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for rest in compositions(n - i, r - 1):
                yield (i, *rest)


def main():
    rows = 0
    for entries in product([0, 1, 2, 5], repeat=3):
        for counts in product(range(4), repeat=3):
            if sum(counts) > 0:
                row(entries, counts)
                rows += 1
    layers = 0
    for counts in product(range(4), repeat=4):
        if sum(counts) > 0:
            mixed(counts)
            layers += 1
    for s in range(3, 14):
        # log(64s) < bit_length(64s), an integer upper bound.
        bound = 8192 * s * s * (64 * s).bit_length()
        _, g = check_blocks(s, 1 + bound // 2)
        assert g >= bound
    for r, h in product(range(2, 7), range(1, 10)):
        assert sum(Q(1, prod(map(factorial, k))) for k in compositions(h, r - 1)) == Q(
            (r - 1) ** h, factorial(h)
        )
    print(f"{rows} rows, {layers} mixed ratios, 11 examples and 45 layer sums passed")


if __name__ == "__main__":
    main()
