#!/usr/bin/env python3
"""Direct the one-dimensional bounds for the two-strip probe (AS6)–(AS7)."""

from fractions import Fraction

from flint import arb, ctx


def cdf(x):
    return (1 + (x / arb(2).sqrt()).erf()) / 2


def main():
    ctx.prec = 100
    low_band = 2 * cdf(arb(1)/4) - 1
    assert 2 * cdf(-arb(5)/4) > low_band
    assert cdf(arb(5)/3) > arb(19)/20
    assert arb(19) / (39 * 2 * arb.pi()).sqrt() < arb(5)/4
    assert 1 - cdf(arb(1)/4) > arb(2)/5
    assert cdf(arb(1)/32) - arb(1)/2 > arb(3)/250
    assert low_band > arb(19)/100

    strip_gain = (
        (Fraction(39, 20) - Fraction(5, 3)) * (Fraction(1, 2) - Fraction(5, 256))
        - Fraction(5, 3) * Fraction(5, 128)
    )
    gain = 2 * Fraction(2, 5) * Fraction(3, 250) * Fraction(19, 100) * strip_gain
    assert gain > Fraction(1, 8000)
    print(f"AS6–AS7: certified first-order gain above {float(gain):.9f} at the simplex")


if __name__ == "__main__":
    main()
