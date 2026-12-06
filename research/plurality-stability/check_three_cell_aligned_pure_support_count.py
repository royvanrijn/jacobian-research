"""Directed constants for the aligned-arc pure-support bound."""

from fractions import Fraction

from flint import arb, ctx


def ball(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def main():
    ctx.prec = 128
    lower, upper = ball(".892"), ball(".920")
    kappa = upper**2 / (1 - upper**2)
    mu = 2 * (ball("17/800") - (1 - (-ball("1/128")).exp() + (-ball("49/18")).exp()) / 4)
    assert mu > 0
    weight_left = (-kappa / 128).exp() / 8
    weight_right = ball("7/3") * (-ball("49/18") * kappa).exp()
    weight = min(weight_left.lower(), weight_right.lower())
    alpha = 2 * lower * mu * weight / (arb.pi() * (1 - lower**2)**2)
    lower_alpha = ball("5e-8")
    assert alpha > lower_alpha
    phi_one = (-arb(1) / 2).exp() / (2 * arb.pi()).sqrt()
    assert 8 * kappa * phi_one * ball("2e-9") < lower_alpha / 2
    radius = arb(3)
    exp_one = arb(1).exp()
    count = 2 * (2 * kappa.sqrt() * (1 + (exp_one * kappa).sqrt() * radius) / lower_alpha).log()
    count += kappa * exp_one * radius**2 / 2
    assert count < 110
    print("Origin slope exceeds", alpha.lower().str(10), "and the derivative zero count is below", count.upper().str(10))


if __name__ == "__main__":
    main()
