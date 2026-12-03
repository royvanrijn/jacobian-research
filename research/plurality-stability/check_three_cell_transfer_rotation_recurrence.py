#!/usr/bin/env python3
"""Directed constants for the transfer rotation inequalities."""

from flint import arb, ctx


def score_envelope(correlation):
    phi0 = (2 * arb.pi()).rsqrt()
    cutoff = (-arb(430728) / 10**6).union(-arb(430727) / 10**6)
    assert (-cutoff.lower() / arb(2).sqrt()).erfc() / 2 < arb(1) / 3
    assert (-cutoff.upper() / arb(2).sqrt()).erfc() / 2 > arb(1) / 3
    density = phi0 * (-cutoff**2 / 2).exp()
    score = arb(1) / 9
    previous, current = arb(0), arb(1)
    factorial = 1
    for degree in range(1, 9):
        factorial *= degree
        score += correlation**degree * (density * current)**2 / factorial
        previous, current = current, cutoff * current - (degree - 1) * previous
    return (score + correlation**9 * 2 / 9).upper()


def ratio_at(r, steps):
    theta = r.acos()
    terminal = (steps * theta).cos()
    assert 0 < terminal < 1 and steps * theta < arb.pi() / 2
    return (arb(steps - 1) / steps + arb(3) / steps * score_envelope(terminal)).upper()


def check_annulus_rate(rate, upper):
    pi = arb.pi()
    slope = (3 / (2 * pi**2)) * ((-rate).acos() / (1 - rate**2).sqrt()
                          + (rate / 2).acos() / (2 * (1 - rate**2 / 4).sqrt()))
    constant = 4 * (slope.sqrt() + 3 / (2 * (2 * pi).sqrt()))
    constant /= pi.sqrt() * (1 - (-arb(11) / 12).exp())
    assert constant < upper


def main():
    ctx.prec = 256
    assert (1 - (-arb(3) / 4).exp()) / (arb(3) / 4) > arb(7) / 10
    assert arb.pi() / arb(6).sqrt() + 1 / arb(2).sqrt() < 2
    assert 3 * (arb(9) / 10).acos() < arb.pi() / 2
    assert 4 * (arb(93) / 100).acos() < arb.pi() / 2
    point = ratio_at(arb(9) / 10, 3)
    lower_band = ratio_at(arb(93) / 100, 3)
    upper_band = ratio_at(arb(19) / 20, 4)
    assert point < arb(81) / 100
    assert lower_band < arb(17) / 20
    assert upper_band < arb(87) / 100
    check_annulus_rate(arb(9) / 10, arb(61) / 10)
    check_annulus_rate(arb(19) / 20, arb(69) / 10)
    assert 186050000 == 6100**2 * 5
    assert 238050000 == 6900**2 * 5
    print("Transfer ratio at .90:", point)
    print("Transfer ratio on [.90,.93]:", lower_band)
    print("Transfer ratio on [.93,.95]:", upper_band)


if __name__ == "__main__":
    main()
