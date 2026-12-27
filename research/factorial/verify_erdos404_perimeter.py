"""Verify the fractional top-digit paths and capped growth at p=257, depth 19.

Run with Python 3.10+ and the standard library. The integers in the new
file are weights per million, in the order of the old signed vectors.
"""

from fractions import Fraction
from pathlib import Path

from verify_erdos404_depth19_virtual import P, SOURCE, read_groups, require

PLAN = Path(__file__).with_name("erdos404_depth19_perimeter.txt")
UNIT = 10**6


def verify_packing(lines, width):
    """Check specialization, unit conversion, masses by sign, and site loads."""
    require(int(next(lines)) == width, "window")
    data = SOURCE.read_text(encoding="ascii").splitlines()
    layers = [9, 10, *range(13, width + 1)]
    checks = iter(data)
    for j in layers:
        list(read_groups(checks, j))  # includes the derivative and site checks
    vectors = iter(data)
    signs = [0] * (P // 2 + 1)
    maximum = 0
    count = 0
    for j in layers:
        # (N-jp)!/(N-width*p)! with width-j factors of p removed.
        factor = 1
        for d in range(j * P, width * P):
            factor = factor * (-(d // P) if d % P == 0 else -d) % P
        require(factor != 0, "transition unit")
        for i in range(3 if j < 11 else 2):
            jj, ii, radius, length = map(int, next(vectors).split())
            a, b, *weights = map(int, next(lines).split())
            require((jj, ii) == (a, b) == (j, i), "group order")
            require(len(weights) == length and min(weights) >= 0, "path weights")
            loads = []
            for t in weights:
                digit, word = next(vectors).split()
                v = int(digit) * factor % P
                signs[min(v, P - v)] += t
                coeff = bytes.fromhex(word)
                if not loads:
                    loads = [0] * len(coeff)
                for k, x in enumerate(coeff):
                    loads[k] += t * abs(x - radius)
            maximum = max(maximum, max(loads))
            count += length
    if width == 20:
        require(next(vectors, None) is None, "extra relation")
    require(signs[0] == 0 and maximum <= UNIT, "site budget")
    least = min(signs[1:])
    mass = Fraction((P // 2) * least, UNIT)
    print(f"{width} layers: {count} vectors, maximum load {maximum}/{UNIT}, "
          f"least sign mass {least}/{UNIT}, balanced mass {mass}")
    return mass


def matrix():
    """Rows of (p-1) times R. Entry 0 is unused."""
    rows = [[] for _ in range(P + 1)]
    for s in range(1, P + 1):
        m = [max(0, min(n, s - n)) for n in range(s + 2)]
        f = [x * (P - x) for x in m]
        for j in range(1, s + 1):
            c = 2 * f[j] - f[j - 1] - f[j + 1] + (P - 1) * (s == j)
            require(c >= 0 and (s == 1 or j < s or c == 0), "triangular sign")
            if c:
                rows[s].append((j, c))
        require(sum(j * c for j, c in rows[s]) == s * (P - 1), "fixed vector")
    return rows


def deficit(mass, rows):
    """Upper bound exp(-mass) sum_j mass^j R^j d(0)/j!, by integer recurrence."""
    a, b = mass.numerator, mass.denominator
    b *= P - 1
    v = [0, *range(P)]  # v[s] initially s-1
    total = v.copy()
    normalizer = 1
    for k in range(1, P - 1):
        v = [a * sum(c * v[j] for j, c in row) for row in rows]
        total = [k * b * old + inc for old, inc in zip(total, v, strict=True)]
        normalizer = k * b * normalizer + (a * (P - 1))**k
    require(all(x == 0 for x in v[:-1]), "last possible term")
    return [Fraction(x, normalizer) for x in total]


def report(mass, mean, thresholds, rows):
    d = deficit(mass, rows)
    require(P - d[P] > mean, "mean")
    print(f"  mean > {mean}")
    for n, s, ratio in thresholds:
        require(2 <= n <= s <= P, "cap")
        prob = 1 - d[s] / (s - n + 1)
        print(f"  at least {n}: cap {s}, lower bound {int(prob*10**6)}/1000000")
        require(prob > ratio, "fraction")


def small_tests():
    """Exhaustive single-fibre check of the directional inequality."""
    for p in (3, 5, 7, 11):
        for bits in range(1, 1 << p):
            n = bits.bit_count()
            gains = [(((bits << t) | (bits >> (p-t))) & ~bits & ((1 << p)-1)).bit_count()
                     for t in range(p)]
            for s in range(1, p + 1):
                m = max(0, min(n, s - n))
                require(sum(min(x, max(0, s-n)) for x in gains) >= m*(p-m),
                        "directional comparison")


def main():
    small_tests()
    rows = matrix()
    lines = iter(PLAN.read_text(encoding="ascii").splitlines())
    short = verify_packing(lines, 12)
    long = verify_packing(lines, 20)
    require(next(lines, None) is None, "extra weight")
    require(short >= Fraction(7, 4) and long >= Fraction(5137, 1000), "budget")
    report(Fraction(7, 4), Fraction(11, 2), [
        (2, 2, Fraction(82, 100)), (4, 8, Fraction(17, 100)),
        (5, 16, Fraction(5, 100)), (6, 53, Fraction(6, 1000))
    ], rows)
    report(Fraction(5137, 1000), 58, [
        (2, 2, Fraction(994, 1000)), (11, 20, Fraction(57, 100)),
        (15, 32, Fraction(47, 100)), (30, 106, Fraction(19, 100)),
        (40, 162, Fraction(1, 10)), (50, 249, Fraction(45, 1000)),
        (59, 257, Fraction(1, 1000))
    ], rows)


if __name__ == "__main__":
    main()
