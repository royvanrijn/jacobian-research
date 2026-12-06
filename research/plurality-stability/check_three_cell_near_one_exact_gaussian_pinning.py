"""Exact scalar replay for EP1–EP3 and a launch-scale example."""

from fractions import Fraction


def power10(exponent):
    if exponent >= 0:
        return Fraction(10**exponent)
    return Fraction(1, 10**(-exponent))


# Check the coefficient estimates in the proof.
assert 10005 * 12_000_000 < 130_000_000_000
assert 9 * 12_000_000 + 2 * 3 * 21_384 < 110_000_000
assert 110_000_000 * Fraction(4, 3) < 150_000_000
assert Fraction(1, 3) - Fraction(4, 3) * Fraction(1, 16) == Fraction(1, 4)
assert sum(Fraction(5, 2)**index / denominator for index, denominator in enumerate([1, 1, 2, 6, 24, 120])) > 10

# Illustrate the scalar weight budget at one rate inside the existing
# refined-clock range. Use upper bounds throughout.
noise = power10(-360)
alpha = power10(-8)
launch_constant = power10(15) / alpha**4
assert power10(52) * noise < power10(-102)**3
coarse_scale = 2 * power10(-102)
assert coarse_scale < 1 / (100 * launch_constant)

comparison_radius = 6 * launch_constant * coarse_scale / noise
assert comparison_radius > 100
midpoint_radius = 2 * comparison_radius
eta = noise**2
clearing_width = (20_000_000 + 2) * coarse_scale
absolute_apex = 6 * clearing_width
nu = 2 * noise * absolute_apex
a = nu * midpoint_radius
b = eta * midpoint_radius**2
assert a + b < Fraction(1, 16)

relative_loss = (
    150_000_000 * eta * comparison_radius**2
    + 130_000_000_000 * eta**3 * midpoint_radius**5 * comparison_radius**2
    + b**3 / 6
    + 2 * a
)
assert relative_loss < Fraction(1, 1000)
assert noise * comparison_radius < power10(-12)

print("PASS EP1–EP3 constants and weighted loss below 1/1000 at noise length 10^-360")
