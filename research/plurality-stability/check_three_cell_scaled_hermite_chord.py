"""Directed correlation interpolation with a cap on the second Hermite weight."""
from fractions import Fraction

from flint import arb, ctx


QUADRATIC_CAP = Fraction(137, 500)
CURVATURE = Fraction(1009, 1000)


def enclose(number):
    number = Fraction(number)
    return arb(number.numerator) / number.denominator


def simplex_terms(rate):
    """Centered stability and its first two derivatives."""
    y = (-rate).acos()
    z = (rate / 2).acos()
    d = (1 - rate**2).sqrt()
    e = (1 - rate**2 / 4).sqrt()
    factor = 3 / (4 * arb.pi()**2)
    value = factor * (y**2 - z**2)
    first = factor * (2 * y / d + z / e)
    second = factor * (
        2 / d**2 + 2 * rate * y / d**3 - 1 / (2 * e**2)
        + rate * z / (4 * e**3)
    )
    return value, first, second


def verify_quadratic_cap():
    low_quantile = 2 * (arb(3) / 2).log() / 3
    high_quantile = arb(3).log() / 3
    radial = low_quantile**2 + (high_quantile - low_quantile)**2 + high_quantile**2
    angular = 9 / (16 * arb.pi()**2)
    assert radial + angular < enclose(QUADRATIC_CAP)
    return radial + angular


def verify_curvature(left, right, cap=CURVATURE, panels=64):
    upper = arb(0)
    for index in range(panels):
        lo = enclose(left + (right - left) * index / panels)
        hi = enclose(left + (right - left) * (index + 1) / panels)
        rate = lo.union(hi)
        value, first, second = simplex_terms(rate)
        estimate = (
            second - 3 * first / rate + 3 * value / rate**2 + enclose(QUADRATIC_CAP)
        ) / (4 * rate**3)
        assert estimate < enclose(cap), (index, estimate)
        upper = max(upper, estimate.upper())
    return upper


def verify_scaled_chord(left, right, left_margin, right_margin, cap=CURVATURE):
    """Check sufficient endpoint margins after converting to the r-squared coordinate."""
    assert 0 < left < right < 1 and left_margin >= 0 and right_margin >= 0
    charge = enclose(cap * (right**2 - left**2)**2 / 2)
    paid = (enclose(left_margin / left).sqrt() + enclose(right_margin / right).sqrt())**2
    assert paid > charge, (paid, charge)
    return (paid - charge).lower()


def main():
    ctx.prec = 100
    print("Uniform second-degree cap:", verify_quadratic_cap())
    left, right = Fraction(".880"), Fraction(".881")
    print("Curvature in the squared-rate coordinate:", verify_curvature(left, right))
    left_margin = Fraction(".0000006")
    for end, right_margin in (
        (".88066", "0"),
        (".88075", ".0000000111"),
        (".88085", ".00000005"),
        (".881", ".00000016"),
    ):
        surplus = verify_scaled_chord(left, Fraction(end), left_margin, Fraction(right_margin))
        print("Conditional join at", end, "requires margin", right_margin, "and pays surplus", surplus)


if __name__ == "__main__":
    main()
