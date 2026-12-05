import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx


def main():
    directory = Path("research/plurality-stability")
    data = json.loads((directory / "three_cell_sharp_angular_diagonal.json").read_text())
    lo, hi = Q(22, 25), Q(9, 10)
    [d900] = [
        row["direction"] for row in data["point_rank_one"] if Q(row["rate"]) == hi
    ]
    other = data["point_rank_two"]["second_direction"]
    assert len(d900) == len(other) == 48
    assert all(type(x) is int for x in d900 + other)
    first, second = [
        tuple(Q(x, 2**24) * hi**j for j, x in enumerate(direction, 1))
        for direction in (d900, other)
    ]
    denominator = sum(
        x**2 / ((2*j) * (2*j - 1) * lo**(2*j - 2))
        for j, x in enumerate(first, 1)
    )
    assert denominator < Q(143719, 10**6)
    x = Q(".239") - Q(".0086")
    y = Q(".206") - Q(".0086")
    radial_lower = Q(16, 25)
    assert x**2 + y**2 > radial_lower * Q(143719, 10**6)

    ctx.prec = 128
    r = arb(hi.numerator) / hi.denominator
    d = 1 - r**2
    cap = 3 / (4 * arb.pi()**2) * (2/d + 2*r*(-r).acos()/(d*d.sqrt()))
    assert cap < arb(21)/4, cap
    charge = (Q(21, 4) - radial_lower) * (hi - lo)**2 / 2
    assert charge == Q(461, 500000)
    assert Q(1, 1000) - charge == Q(39, 500000)

    alpha = second[0] / first[0]
    coefficients = tuple(v - alpha*u for u, v in zip(first, second, strict=True))
    assert coefficients[0] == 0
    center_1 = (Q(29598001, 125000000), Q(165768159, 10**9))
    center_2 = (Q(101775203, 10**9), Q(94776117, 10**9))
    x, y = (v - alpha*u for u, v in zip(center_1, center_2, strict=True))
    squared_norm = x**2 + y**2 + (y - x)**2
    for s, target in [(Q(".95"), Q(".000785")), (Q(".975"), Q(".001844"))]:
        q = s / hi
        weights = [
            s**(2*j) - hi**(2*j) * (q + (2*j - 1)*(q**2 - q))
            for j in range(1, len(coefficients) + 1)
        ]
        assert weights[0] == 0 and all(w > 0 for w in weights[1:])
        weighted_denominator = sum(
            c**2 / w for c, w in zip(coefficients[1:], weights[1:], strict=True)
        )
        reserve = squared_norm / weighted_denominator
        assert reserve > target
        print(f"RCC3, .9 to {float(s)} radial reserve {float(reserve):.12f}")
    print(f"RCC1 denominator {float(denominator):.12f}")
    print(f"simplex curvature cap at .9 {cap}")
    print(f"RCC2 charge {float(charge):.12f}")


if __name__ == "__main__":
    main()
