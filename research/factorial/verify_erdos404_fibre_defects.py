"""Exact depth-19 thresholds from the one-use fibre inequalities."""

from fractions import Fraction
from functools import lru_cache

from verify_erdos404_depth19_virtual import P, SOURCE, read_groups, require, root_floor


def endpoints(groups, h, cap):
    """Lower bound for F(1), upper bound for F(cap), using rational intervals."""
    require(2 <= h < cap <= P, "cap range")
    lower, upper = Fraction(1), Fraction(cap)
    unit = Fraction(1, 10**9)
    for k, d in groups:
        a = root_floor(min(k, cap), d)
        b = root_floor(h**(d - 1) * min(cap, h + k - 1), d)
        c_lo = (b - a - unit) / (h - 1)
        c_hi = (b + unit - a) / (h - 1)
        require(c_lo >= 0 and a >= 1, "negative slope or argument")
        lower = a + c_lo * (lower - 1)
        upper = a + unit + c_hi * (upper - 1)
    return lower, upper


def certify(groups, h, cap, denominator):
    lower, upper = endpoints(groups, h, cap)
    require(upper >= cap and denominator * (lower - h) > upper - h,
            "threshold comparison failed")
    print(f"{len(groups)} groups, fraction with >= {h+1} lifts > 1/{denominator}")


def small_cases(p, q):
    """Test (1) and (7) for one step, up to translating both sets."""
    modulus = p * q
    whole = (1 << modulus) - 1
    fibres = [sum(1 << (x + q * j) for j in range(p)) for x in range(q)]
    ratios = [(1, p + 1), (1, 2), (p - 1, p)]
    # Each nonempty input can be translated independently to contain zero.
    masks = range(1, whole + 1, 2)
    sizes = {a: [(a & f).bit_count() for f in fibres] for a in masks}
    weights = {a: [sum(x**s * y**(p-s) - x**p for s in profile)
                   for x, y in ratios]
               for a, profile in sizes.items() if min(profile) > 0}
    scale = 10**9

    @lru_cache(maxsize=None)
    def capped_upper(d, k, cap, count):
        x = min(cap, count)
        n = x**(d-1) * min(cap, x + k - 1)
        low = int(root_floor(n, d) * scale)
        return low + int(low**d < n * scale**d)

    for v in masks:
        shifts = [i for i in range(1, modulus) if v & (1 << i)]

        def add(a):
            union = a
            for i in shifts:
                union |= ((a << i) & whole) | (a >> (modulus - i))
            return union

        repeated = 1
        gains = []
        for d in range(1, 4):
            repeated = add(repeated)
            gains.append((d, max(sizes[repeated])))
        for a, before in weights.items():
            b = add(a)
            if b == whole:
                continue  # zero on the left of (1)
            for (x, y), initial, final in zip(ratios, before, weights[b], strict=True):
                for d, k in gains:
                    require(final**d * k * y <= initial**d * (y + (k-1)*x),
                            "small-group contraction failed")
            for cap in range(2, p+1):
                lhs = scale * sum(min(cap, t) for t in sizes[b])
                for d, k in gains:
                    rhs = sum(capped_upper(d, k, cap, t) for t in sizes[a])
                    require(lhs >= rhs, "capped growth failed")
    print(f"p={p}, q={q}, {len(masks) * len(weights)} normalized set pairs passed")


def main():
    small_cases(3, 3)
    small_cases(5, 2)
    lines = iter(SOURCE.read_text(encoding="ascii").splitlines())
    groups = []
    for layer in (9, 10, *range(13, 21)):
        groups.extend(read_groups(lines, layer))
    require(next(lines, None) is None and len(groups) == 22, "input length")
    require(sum(Fraction(1, d) for _, d in groups) < Fraction(17, 20),
            "repetition cost sum")
    certify(groups[:6], 3, 132, 520)
    certify(groups, 10, 139, 200)
    certify(groups, 14, 208, 1720)


if __name__ == "__main__":
    main()
