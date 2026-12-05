"""Directed constants for the balanced pair-kernel obstruction to DC6."""

from flint import arb, ctx


def main():
    ctx.prec = 100
    left, right = arb("0.90"), arb("0.91")
    eta, half_width = arb("0.000001"), arb("0.45")
    bump_mass = arb(256) / 315

    assert 8 / arb(7).sqrt() * (arb(6) / 7)**3 < 2
    third_derivative_bound = (
        144 * 2 / (3 * arb(3).sqrt())
        + 336 * arb("0.4") * arb("0.6") * arb("0.6").sqrt()
    )
    assert third_derivative_bound < 118
    change = eta * arb(3).exp() * 3 * (4 * 119 + 2 * 8**2) * 2 / half_width
    assert change < arb("0.162")
    base_upper = 1 - 3 * arb("0.9").acos() / (2 * arb.pi())
    assert base_upper < arb("0.79")

    exponent = (half_width * right - 2 * right**2) / (1 - right**2)
    lower_gain = (
        eta * left**7 / (8 * arb.pi() * (1 - left**2)**6)
        * half_width * bump_mass**3 * exponent.exp()
    )
    assert lower_gain > arb("0.000000069")
    print("Uniform increase of DC6 exceeds", lower_gain.lower())


if __name__ == "__main__":
    main()
