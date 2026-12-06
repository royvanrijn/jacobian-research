"""Check the uniform gains for the auxiliary-shell replacements."""

from fractions import Fraction

from flint import arb, ctx


def ball(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def kappa(rate):
    return rate * rate / (1 - rate * rate)


def main():
    ctx.prec = 128
    lower, upper = ball(".892"), ball(".920")
    assert (-ball(".1")).exp() > ball(".9")
    assert lower.asin() / arb.pi() > ball(".35")
    assert kappa(upper) < ball("5.511")
    kernel = (-ball(".2") * kappa(upper)).exp() / (1 - lower * lower)
    assert kernel > ball("1.60")
    density = ball(".9")
    mass = ball(".005")
    gap = mass / 10
    radius = ball(".1")
    second = (gap + radius) / 10 + (gap + radius) / density + 2 * mass / (3 * density**2)
    assert second < ball(".126")
    core_gain = 4 * ball(".35") * ball("1.60") - kappa(upper)**2 * second / 2 - ball(".2")
    assert core_gain > ball(".12")

    upper = ball(".944")
    core = ball(".104")
    kernel = min(((1 + pressure) * (-2 * core * pressure).exp()).lower()
                 for pressure in (kappa(lower), kappa(upper)))
    step = ball(".027")
    width = ball(".013")
    total_mass = (ball(8) / 3) * (-ball(".01") - 2 * step).exp() * (1 - (-ball(".008")).exp())
    third = (3 * step / 2 + width / 2)**3 / 4 + 3 * (step / 2 + width / 2)**3 / 4
    separated_gain = lower.asin() / arb.pi() * kernel * total_mass - kappa(upper)**3 * third / 6 - ball(".004")
    assert separated_gain > ball(".004")

    assert ball(".89").asin() / arb.pi() > ball(".34")
    assert (-(1 - ball(".89")**2) / 2).exp() > density
    scaled_second = (ball(".002") + ball(".5")) * (ball(".1") + 1 / density) + ball(".04") / (3 * density**2)
    assert scaled_second < ball(".625")
    scaled_gain = 4 * ball(".34") * (-arb(1)).exp() - scaled_second / 2 - ball(".08")
    assert scaled_gain > ball(".10")
    width_scale = ball(".43")
    max_width = width_scale * (2 * (1 - lower * lower)).sqrt()
    exponent = -2 * (1 - lower) / (1 + lower) - max_width - width_scale**2 / 4
    local_mass_kernel = (8 * (-ball(".5")).exp() * ball(".06") * exponent.exp()
                         / (3 * arb.pi() * (3 + 2 * width_scale).sqrt()))
    local_third = (ball(".215")**3 + 3 * ball(".095")**3) / (4 * arb(6).sqrt())
    local_gain = ball(".35") * local_mass_kernel - local_third - ball(".0016")
    assert local_gain > ball(".0006")
    print("Auxiliary core, separated and scaled shell margins passed.")


if __name__ == "__main__":
    main()
