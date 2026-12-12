"""Exact D900 variance and first-chaos separation for cross-rotation tests."""
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


def main():
    path = Path(__file__).with_name("three_cell_sharp_angular_diagonal.json")
    rows = json.loads(path.read_text())["point_rank_one"]
    direction, = [r["direction"] for r in rows if Q(r["rate"]) == Q(9, 10)]
    assert len(direction) == 48 and all(type(d) is int for d in direction)
    # Ordinary monomial coefficients of the fixed physical probe.
    poly = [sum(Q(d, 2**24) * Q(9, 10)**j * comb(j, k) * (-1)**k / factorial(k)
                for j, d in enumerate(direction, 1) if j >= k) for k in range(49)]
    moments = [Q(comb(2*n, n) * factorial(n), 4**n) for n in range(97)]
    mean = sum(x * moments[i] for i, x in enumerate(poly))
    var = sum(x * y * moments[i+j] for i, x in enumerate(poly)
              for j, y in enumerate(poly)) - mean**2
    assert Q(".901453") < var < Q(".901454")
    # pi < 3.14160, e.g. by the alternating sums in Machin's identity.
    def atan_sum(q, n):
        return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    pi_upper = 16*atan_sum(5, 7) - 4*atan_sum(239, 2)
    assert pi_upper < Q("3.14160")
    coefficient = 3 / (2 * pi_upper**2 * var)
    assert coefficient > Q(".16859")
    for radius, gap in [(".0259", ".000113"), ("1e-8", "1.68e-17")]:
        assert Q(".16859") * Q(radius)**2 > Q(gap)
        print("head norm >", radius, "implies first-weight deficit >", gap)
    print("Gamma(1/2,1) probe variance in (.901453,.901454), coefficient > .16859")


if __name__ == "__main__":
    main()
