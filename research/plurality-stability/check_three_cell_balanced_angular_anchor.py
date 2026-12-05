"""Directed bounds for the quota repair and fourth-moment examples."""

from flint import arb, ctx


def tail_mass(x, major, minor):
    return (major * (-x / major).exp() - minor * (-x / minor).exp()) / (major - minor)


def tail_square(x, major, minor):
    def one_tail(scale):
        return scale * (-x / scale).exp() * (x**2 + 2 * scale * x + 2 * scale**2)

    return (one_tail(major) - one_tail(minor)) / (major - minor)


def tail_exponential(x, major, minor, decay):
    major_rate = 1 / major + decay
    minor_rate = 1 / minor + decay
    return ((-major_rate * x).exp() / major_rate
            - (-minor_rate * x).exp() / minor_rate) / (major - minor)


def check_quota_repair(anchor, dilation_squared):
    delta = arb(1) / 10**8
    pi = arb.pi()
    start = arb(3).log() * dilation_squared
    stop = start + dilation_squared * delta
    surplus = delta / (2 * pi) * (
        1 - 2 * ((arb(2) / 3).log() * dilation_squared).exp() + (-start).exp()
    )
    assert surplus > arb(6) * delta / 1000
    assert dilation_squared + 1 / (2 * pi) < 2
    kernel_supremum = (2 * anchor * stop / (1 + anchor)).exp() / (1 - anchor**2)
    assert kernel_supremum < 20
    assert 640 * delta**2 < 2 * surplus
    first_amplitude = 3 * arb(3).sqrt() / (2 * pi)
    mode_energy = anchor / 3 * (first_amplitude * (2 * start).sqrt()
                                * ((-start).exp() - (-stop).exp()))**2
    assert mode_energy > delta**2 / 20
    print("Ordinary quota sample: residual retention >", mode_energy,
          "and linear repair charge >", 2 * surplus)


def check_radial_moment(base, normalizer, decay):
    major = 2 * (1 + base)
    minor = 2 * (1 - base)
    mass = arb(1) / 10**6
    lower_weighted_average = (arb(3) / 4)**2 / normalizer

    left = arb(8) / 10000
    right = arb(274) / 5
    price = (right**2 - left**2) / ((-decay * left).exp() - (-decay * right).exp())
    level = left**2 + price * (-decay * left).exp()

    def tail_dual(x):
        return (tail_square(x, major, minor)
                + price * tail_exponential(x, major, minor, decay)
                - level * tail_mass(x, major, minor))

    integral = tail_dual(arb(0)) - tail_dual(left) + tail_dual(right)
    upper = level - price * lower_weighted_average + integral / mass
    assert upper < 1952

    unanchored_cutoff = arb(10541) / 200
    assert tail_mass(unanchored_cutoff, major, minor) < mass
    assert tail_square(unanchored_cutoff, major, minor) / mass > 3200
    print("Conditional fourth moment upper bound:", upper)


def check_transported_probe(anchor):
    upper = arb(91) / 100
    decay = (upper / anchor - 1) / (2 * (1 - upper**2))
    reserve = (1 - arb(3) / 51)**2 * (-2 * decay).exp() / (arb(11) / 10)
    assert reserve > arb(66) / 100
    print("Conditional reserve from the exactly transported probe:", reserve)


def main():
    ctx.prec = 160
    base = arb(9) / 10
    anchor = arb(22) / 25
    d = 1 - base**2
    dilation_squared = base * (1 - anchor**2) / (anchor * d)
    normalizer = base * dilation_squared / anchor
    decay = (base / anchor - 1) / (2 * d)
    check_quota_repair(anchor, dilation_squared)
    check_radial_moment(base, normalizer, decay)
    check_transported_probe(anchor)


if __name__ == "__main__":
    main()
