"""Directed signed upper-anchor constants for balanced orbit exchanges."""

from fractions import Fraction

from flint import arb, ctx

import check_three_cell_upper_anchor_dilation as anchor


def check():
    ctx.prec = 100
    anchor.spectrum()
    split = anchor.split
    low = anchor.verify_patch(anchor.cutoff_low, Fraction(0), split)
    high = anchor.verify_patch(anchor.cutoff_high, split, Fraction(1))
    p = arb(split.numerator) / split.denominator
    assert 2 * p - 1 + 4 * anchor.rhi / anchor.d(anchor.rhi) * p * (1 - p) < 0
    assert (1 - anchor.ql) / 2 < p

    radius = arb(anchor.cutoff_high)
    tail_poly = anchor.curv * (-radius).exp() * (
        2 * radius**3 + 10 * radius**2 + 24 * radius + 24
    )
    radius = arb(anchor.cutoff_low)
    t = 1 - anchor.ap
    tail_exp = (
        anchor.ee * anchor.c * p**2 / 2 * anchor.ap * (-t * radius).exp()
        * (radius**2 / t**2 + 4 * radius / t**3 + 6 / t**4)
    )
    tail = tail_poly + tail_exp
    assert tail < arb(3736658) / 10**16

    weight = arb(anchor.bound)
    slope = weight - anchor.alpha * anchor.c_dil
    mixed = 4 / (3 * arb(3).sqrt())
    linear_mixed = weight * 2 * anchor.rhi / 9 + slope * mixed
    assert linear_mixed > weight

    delta = arb(139) / 10**13
    L = -(delta.log())
    cap = tail + delta * (linear_mixed + mixed * (6 * L**2 + 36 * L + 60))
    assert cap < arb(1498066) / 10**13 < arb(3) / 20000000

    payment = anchor.gamma * anchor.c_dil
    assert 2 * payment > weight
    assert 3 * payment > slope
    print("UA4 ray boxes", low, high, "tail", tail)
    print("Dilation at beta + mixed mass <= 1.39e-11", cap)


if __name__ == "__main__":
    check()
