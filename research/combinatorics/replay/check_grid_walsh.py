"""Exact dual certificate excluding a size-64 tricolored matching in F_2^8."""

from itertools import product
from math import prod

# Type, denominator, square costs, odd discounts, 2 mod 4 discounts,
# then (odd coordinate, squared coordinate, cost) with zero-based indices.
CERTIFICATE = {
    "ZZZ": (7, (23, 23, 23), (0, 0, 0), (0, 0, 0), []),
    "QZZ": (3, (10, 10, 10), (0, 0, 0), (39, 0, 0), []),
    "QQZ": (4, (14, 11, 17), (0, 0, 0), (54, 44, 0), []),
    "QQQ": (6, (21, 22, 21), (0, 0, 0), (84, 40, 84), []),
    "LLZ": (3, (10, 10, 10), (20, 0, 0), (0, 0, 0), [(0, 2, 1)]),
    "LLQ": (7, (23, 23, 23), (52, 0, 0), (0, 0, 77), [(0, 1, 7)]),
    "BLZ": (3, (10, 10, 10), (20, 0, 0), (39, 0, 0), [(0, 2, 1)]),
    "BLQ": (5, (17, 21, 14), (38, 0, 0), (66, 0, 53), [(0, 2, 2)]),
    "BBZ": (4, (12, 13, 17), (24, 0, 0), (46, 52, 0), []),
    "BBQ": (11, (40, 39, 39), (80, 0, 0), (93, 154, 134), [(0, 1, 1)]),
    "LLL": (17, (56, 56, 56), (58, 58, 58), (0, 0, 0), [(0, 1, 2), (0, 2, 2), (1, 0, 2), (1, 2, 2), (2, 0, 2), (2, 1, 2)]),
    "BLL": (7, (23, 23, 23), (20, 26, 26), (78, 0, 0), [(1, 2, 3), (2, 1, 3), (2, 2, 1)]),
    "BBL": (15, (44, 48, 64), (46, 46, 67), (161, 161, 0), [(2, 0, 4), (2, 2, 1)]),
    "BBB": (5, (18, 18, 18), (18, 18, 18), (61, 61, 52), []),
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def profiles():
    # The three linear forms sum to zero. Within each of the two groups
    # (nonzero and zero forms), put the nonzero quadratics first.
    for r in (0, 2, 3):
        for h in range(r + 1):
            for j in range(4 - r):
                yield "B" * h + "L" * (r - h) + "Q" * j + "Z" * (3 - r - j)


def allowed(t, x):
    if x % 2:
        return t in "BL"
    if x % 4:
        return t in "BQ"
    return True


def verify(profile, row):
    d, a, b, c, pairs = row
    require(d > 0 and len(a) == len(b) == len(c) == 3, profile)
    require(all(v >= 0 for v in b + c), profile)
    require(all(0 <= i < 3 and 0 <= j < 3 and v >= 0 for i, j, v in pairs), profile)
    # First check the inequality on every individual possible frequency.
    domains = [[x for x in range(33) if allowed(t, x)] for t in profile]
    count = 0
    for x in product(*domains):
        if sum(x) % 2:
            continue
        count += 1
        cost = sum(a[i] * u**2 - b[i] * (u % 2) - c[i] * (u % 4 == 2)
                   for i, u in enumerate(x))
        cost += sum(v * (x[i] % 2) * x[j]**2 for i, j, v in pairs)
        target = d * prod(x) if sum(x) <= 32 else 0
        require(cost >= target, (profile, x, cost, target))

    # Then sum the costs over the 255 nonzero frequencies.
    total = 3072 * sum(a) + 2048 * sum(v for _, _, v in pairs)
    for i, t in enumerate(profile):
        if t in "BL":
            total -= 128 * b[i]
        if t in "BQ":
            total -= (32 if t == "B" else 64) * c[i]
    margin = 30720 * d - total
    require(margin > 0 and count > 0, (profile, margin))
    return count, margin


def main():
    require(set(profiles()) == set(CERTIFICATE), "incomplete type table")
    checks = [verify(p, CERTIFICATE[p]) for p in profiles()]
    # The zero inequality passes every pointwise test but cannot separate.
    for broken in ((1, (0,) * 3, (0,) * 3, (0,) * 3, []),
                   (1, (10,) * 3, (0,) * 3, (0,) * 3, [])):
        try:
            verify("ZZZ", broken)
        except ValueError:
            continue
        raise AssertionError("invalid row accepted")
    print(f"{len(checks)} profiles, {sum(n for n, _ in checks)} pointwise checks, "
          f"least cleared margin {min(m for _, m in checks)}, two bad rows rejected")


if __name__ == "__main__":
    main()
