"""Replay the virtual sums and one-use growth estimates. Python 3, no dependencies."""

from fractions import Fraction
from pathlib import Path

P = 257
FIRST = {4, 9, 43, 115, 143, 165, 199, 211, 234}
SECOND = {45, 59, 71, 73, 122, 130, 160, 171, 181, 201}
SOURCE = Path(__file__).with_name("erdos404_depth19_virtual.txt")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def weights(j):
    """Constant and linear terms in (N-jp)! units at X=0."""
    q = P ** (j + 18)
    guard = P ** (j - 1)
    require(q <= P**38 and P**19 * guard == q, "Taylor precision")
    a, b = 1, 0
    values = [(a, b)]
    for i in range(1, P):
        w = i - j * P
        a, b = a * w % q, (a + b * w) % guard
        values.append((a, b))
    return values


def anchor_test(offsets, values):
    sums = {0}
    for t in offsets:
        sums |= {(z + values[t][0]) % P for z in sums}
    require(len(sums) == P, "incomplete anchor")


def read_groups(lines, j):
    values = weights(j)
    anchor_test(FIRST, values)
    reserved = FIRST
    parts = 3
    if j >= 13:
        anchor_test(SECOND, values)
        require(not FIRST & SECOND, "overlapping anchors")
        reserved = FIRST | SECOND
        parts = 2
    sites = sorted(set(range(P)) - reserved)
    used = set()
    for i in range(parts):
        jj, ii, r, count = map(int, next(lines).split())
        require((jj, ii) == (j, i) and 0 < r <= 127 and 1 <= count <= 128,
                "group header")
        indices = sites[i::parts]
        require(not used.intersection(indices), "overlap")
        used.update(indices)
        digits = {0}
        for _ in range(count):
            raw, data = next(lines).split()
            digit = int(raw)
            coeffs = [x - r for x in bytes.fromhex(data)]
            require(len(indices) == len(coeffs) and max(map(abs, coeffs)) <= r,
                    "coefficient range")
            a, b = (sum(c * values[t][s] for c, t in zip(coeffs, indices, strict=True))
                    for s in (0, 1))
            require(a % P**(j + 18) == digit * P**(j + 17), "constant guard")
            require(b % P**(j - 1) == 0, "linear guard")
            digits.update((digit, -digit % P))
        require(len(digits) == 2 * count + 1, "repeated direction")
        yield len(digits), 2 * r
    require(used == set(sites), "site partition")


def root_floor(n, d):
    """Lower enclosure for n**(1/d) in units of 10**(-9)."""
    scale = 10**9
    lo, hi = 0, (n + 1) * scale
    target = n * scale**d
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    return Fraction(lo, scale)


def bounds(groups, k, exponent, cutoff, density):
    # The first factor acts on a transversal and needs no exponent payment.
    sigma = 1 + sum(Fraction(1, d) for _, d in groups[1:])
    require(sigma <= exponent, "moment order")
    gain = Fraction(1)
    for count, d in groups:
        gain *= root_floor(count, d)
    require(gain > cutoff, "singleton or moment estimate")
    # Upper enclosures for k**exponent and p**exponent.
    def upper(x):
        whole, rem = divmod(exponent.numerator, exponent.denominator)
        return x**whole * (root_floor(x**rem, exponent.denominator) + Fraction(1, 10**9))
    require((1-density) * upper(k) + density * upper(P) < cutoff, "tail estimate")
    print(f"{len(groups)} groups, gain > {cutoff}, moment order <= {exponent}, "
          f"fraction with >= {k+1} lifts > {density}")


def tagged_seeds(lines, J, j, i, r, low):
    """Check exact low cancellations and recover bounded words of all directions."""
    require(list(map(int, (h := next(lines).split())[:4])) == [J, j, i, r]
            and len(h) == 5, "tagged group header")

    def direction(v):
        return (v[1] + 9 * v[3] + 81 * v[5]) % P

    seeds = []
    for _ in range(int(h[4])):
        v = tuple(x - r for x in bytes.fromhex(next(lines)))
        require(len(v) == len(low) and max(map(abs, v)) <= r, "tagged word range")
        require(all(v[t] == 2 * v[t + 1] for t in (0, 2, 4)), "uncancelled tag")
        require(sum(x * a for x, a in zip(v, low, strict=True)) == 0, "low sum")
        seeds.append(v)
    found = {0: (0,) * len(low)}
    for _ in range(4):
        old = list(found.values())
        for v in seeds:
            for w in old:
                y = (direction(v) + direction(w)) % P
                if y in found:
                    continue
                u = tuple(x + z for x, z in zip(v, w, strict=True))
                if max(map(abs, u)) <= r:
                    found[y] = u
                    found[-y % P] = tuple(-x for x in u)
        if len(found) == P:
            return
    raise ValueError("incomplete tagged directions")


def obstruction(groups):
    lines = iter(SOURCE.with_name("erdos404_depth19_tagged.txt").read_text(
        encoding="ascii").splitlines())
    for J, m in ((12, 6), (20, 22)):
        low = [1]
        for t in range(1, J * P):
            low.append(low[-1] * (t - J * P) % P**19)
        g = 0
        for j in (9, 10, *range(13, J + 1)):
            sites = sorted(set(range(P)) - FIRST - (SECOND if j > 10 else set()))
            parts = 3 if j < 11 else 2
            for i in range(parts):
                digits = [low[(J-j) * P + t] for t in sites[i::parts]]
                tagged_seeds(lines, J, j, i, groups[g][1] // 2, digits)
                g += 1
        require(g == m and (J - 10) * (P - len(FIRST)) <= 2480, "group allocation")
        require(2480 * P**19 * 4**(3*m) < P**(J+17), "tag overflow")
        print(f"J={J}, tagged model preserves precision 19, full repeated fibres in {m} groups")
    require(next(lines, None) is None, "trailing tagged input")


def main():
    lines = iter(SOURCE.read_text(encoding="ascii").splitlines())
    groups = []
    for j in (9, 10, *range(13, 21)):
        group = list(read_groups(lines, j))
        print(j, *group)
        groups.extend(group)
    require(next(lines, None) is None, "trailing input")
    bounds(groups[:6], 3, Fraction(63, 50), Fraction(481, 100), Fraction(1, 1400))
    bounds(groups, 10, Fraction(9, 5), Fraction(72), Fraction(1, 2500))
    obstruction(groups)


if __name__ == "__main__":
    main()
