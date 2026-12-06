"""Directed radial bounds for reciprocal angular impurity."""

from fractions import Fraction

from flint import arb, ctx


def ball(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def main():
    ctx.prec = 128
    lower, upper = ball(".4"), ball(".5")
    pi = arb.pi()
    phi_zero = 1 / (2 * pi).sqrt()
    phi_one = phi_zero * (-ball(".5")).exp()
    worst = arb(1)
    for index in range(280):
        lo = ball(Fraction(223, 250) + Fraction(index, 10000))
        hi = ball(Fraction(223, 250) + Fraction(index + 1, 10000))
        rate = lo.union(hi)
        variance = 1 - rate * rate
        gradient = 2 * rate * phi_zero / variance.sqrt()
        hessian = 4 * rate * rate * phi_one / variance
        angular = (hi * upper * upper / (1 - hi * hi)).upper()
        scaled_bessel = (-angular).exp() * angular.bessel_i(0)
        exponent = rate * lower * lower / (1 + rate)
        exponent -= rate * (upper - lower)**2 / (2 * variance)
        coefficient = (rate * (upper - lower) * exponent.exp() * scaled_bessel
                       * (-upper * upper / 2).exp()
                       / (variance * pi * pi * (gradient + upper * hessian)))
        assert coefficient > ball(".00454"), (index, coefficient)
        worst = min(worst, coefficient.lower())
    binary_average = ball(".6") * (-ball(".64")).exp() / (pi*pi * (2*phi_zero + ball("3.2")*phi_one))
    assert binary_average > ball(".02038")
    print("Radial constant >", worst.str(10), "and binary mean >", binary_average.lower().str(10))


if __name__ == "__main__":
    main()
