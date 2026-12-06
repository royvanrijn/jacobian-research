"""Directed relative kernel margins for compensating mixed-orbit phases."""

from flint import arb, ctx


def main():
    ctx.prec = 100
    lower, upper = arb(9) / 10, arb(47) / 50
    narrow = arb(1) / 100
    wide = arb(1) / 5
    aperture = arb.pi() / 30
    mass = arb(1) / 200
    lo_pressure = lower / (1 + lower)
    hi_pressure = upper / (2 * (1 + upper))
    lo_noise = lower / (2 * (1 - lower**2))
    hi_noise = upper / (2 * (1 - upper**2))
    for base, width in ((1, narrow), (3, wide)):
        far = base + width
        assert (-arb(base)**2 / 2).exp() - (-far**2 / 2).exp() > mass
        same_distance_sq = width**2 + 2 * far**2 * (1 - (2 * aperture).cos())
        same_exp = lo_pressure * base**2 - hi_noise * same_distance_sq
        assert same_exp > arb(29) / 100
        print("Same-copy exponent lower at radius", base, same_exp)

    cross_exp = hi_pressure * ((1 + narrow)**2 + (3 + wide)**2) - lo_noise * (2 - narrow)**2
    assert cross_exp < -arb(66) / 10
    gain = (arb(29) / 100).exp() / 3 - arb(16) / 9 * (-arb(66) / 10).exp()
    assert gain > arb(11) / 25
    print("Different-copy exponent upper", cross_exp)
    print("Relative self-energy gain lower", gain)


if __name__ == "__main__":
    main()
