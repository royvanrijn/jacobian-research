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


def check_reverse_tilt():
    ctx.prec = 100
    variance = arb(19) / 100
    medium_radius = arb(101) / 100
    cut = arb(9) / 4
    radial_mass = arb(1) / 200
    angle = arb.pi() / 30
    mixed = (arb(3).sqrt() / (2 * arb.pi()) * (1 - angle.cos()) * radial_mass
             / variance * (-(1 / variance - 1) * medium_radius**2 / 2).exp())
    tail = (cut + variance / cut) * (-cut**2 / (2 * variance)).exp()
    assert mixed > tail
    assert mixed / tail > arb(118) / 100
    assert mixed - tail > arb(69) / 10**8
    assert (1 - tail / mixed) / 3 > arb(1) / 20
    print("Reverse mixed tilt lower", mixed)
    print("Arbitrary exterior tilt upper", tail)
    print("Worst-rate tilt ratio", mixed / tail)


def check_annular_tilt():
    ctx.prec = 100
    low_r, high_r = arb(9) / 10, arb(24) / 25
    t_min, t_max = 1 - high_r**2, 1 - low_r**2
    a, b = arb(1) / 4, arb(3) / 4
    alpha = arb(1) / 1000
    cut = arb(29) / 10

    def scaled_radial_first(t):
        scale = (2 * t).sqrt()
        return t * (a * (-a*a/(2*t)).exp() - b * (-b*b/(2*t)).exp()
                    + (arb.pi()*t/2).sqrt()
                    * ((b/scale).erf()-(a/scale).erf()))

    radial = scaled_radial_first(t_min)
    assert radial > arb(".02155")
    bad = (16 * arb.pi() * b * (1 - alpha.cos() + alpha.sin() / 2)
           / (arb(1).exp() * low_r * radial))
    assert bad < arb(358) / 1000
    lower_mixed = (arb(3).sqrt() / arb.pi() * (1 - 2*arb(358)/1000)
                   * (1 - (alpha/2).cos()) * radial / t_max)
    upper_tail = (cut + t_max/cut) * (-cut**2/(2*t_max)).exp()
    assert lower_mixed > arb(222) / 10**11
    assert upper_tail < arb(726) / 10**12
    print("Bad tilted weight fraction", bad)
    print("Mixed inner tilt lower", lower_mixed)
    print("Arbitrary exterior tilt upper", upper_tail)


if __name__ == "__main__":
    main()
    check_reverse_tilt()
    check_annular_tilt()
