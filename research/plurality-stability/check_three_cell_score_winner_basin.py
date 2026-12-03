#!/usr/bin/env python3
"""Directed scalar margins for the exact-kernel winner basin (LW3–LW4)."""

from flint import arb, ctx


def verify():
    ctx.prec = 256
    lower, upper = arb(9) / 10, arb(19) / 20
    alpha = arb(19) / 78 + arb(10)**-4
    beta = arb(1) / 4 - alpha
    one = arb(1)
    pi = arb.pi()
    ell = 3 / (2 * (2 * pi).sqrt())
    phi_zero = one / (2 * pi).sqrt()
    sigma_lower = (1 - upper**2).sqrt()
    assert ell**2 / (ell + 2) > one / 10
    assert ell > one / 2
    assert (2 / pi).sqrt() / sigma_lower < 3
    assert upper * arb(2).sqrt() / sigma_lower**2 < 20
    eta = arb(97) / 5000
    assert ell * (1 - upper) * (1 - 1 / (3 * upper)) > eta
    assert 3 * lower**2 > 1
    assert (1 / (1 - upper**2) + 1) / lower < 13
    assert (5000 / one.exp()).sqrt() < 43
    assert 86 / (1 - upper**2)**2 < 10000
    assert (2 * alpha * one.exp()) > 1

    assert (2 * alpha).exp() < 2
    assert (4 * alpha).exp() < 3
    assert 1 / (1 - 4 * alpha) < 78
    assert 78 < 9**2
    assert 2 * phi_zero < 1
    assert phi_zero**2 * arb(-2).exp() > one / 60

    radius = 71
    strip = arb(10)**-29
    scale = arb(10)**-578
    assert arb(10)**-1157 / lower < scale**2
    weight = (alpha * radius**2).exp()
    assert weight < arb(10)**534
    error = 1000 * ((-beta * (radius**2 - 1)).exp() + strip.sqrt() + weight * scale / strip)
    assert error < 2 * arb(10)**-11
    assert 500 * scale * error < strip / 20
    assert (1 + 40 * strip) * (1 + 4 * strip**2) < 1 + 50 * strip
    assert (2 / (1 - 20 * strip)).sqrt() < arb(3) / 2
    assert 3 * arb(3).sqrt() * 60 + 10800 * error + 41 < 1000
    assert 10**4 * 500 + 13 * 501 * 42 < 53 * 10**5
    assert (10**4 + 13 * 42) * 251 + 3 * 10**6 < 57 * 10**5
    gain = eta**2 - 12 * 10**6 * error
    assert gain > one / 20000
    return error, gain


def verify_core_budget():
    core_radius = 76
    beta = arb(1) / 4 - arb(19) / 78 - arb(10)**-4
    tail_margin = 13 * 250**2 * (-2 * beta * (core_radius**2 - 1)).exp()
    assert tail_margin < arb(10)**-24
    assert 13 * 250**2 < 10**6
    comparison_rate = arb(39) / 40
    weight_exponent = (1 + 3 * comparison_rate) / (8 * (1 + comparison_rate))
    assert 2 * (158 + 2 * 13) < 500
    assert 158 < 13**2
    assert (2 * weight_exponent).exp() < 2
    assert 4 * 6 * 500 * 10 < 350**2
    assert 1 / (1 - comparison_rate**2) + 1 < 22
    assert arb(22 * 350**2) / (arb(9) / 10) < 3 * 10**6
    hermite_tail = 3 * 10**6 * (arb(38) / 39)**1000
    assert hermite_tail < arb(10)**-4
    assert 2 - (1 + 10**10) * tail_margin > arb(199) / 100
    assert (-arb(core_radius**2) / 2).exp() < arb(10)**-1157 / 2
    return tail_margin, hermite_tail


if __name__ == "__main__":
    error, gain = verify()
    print("Explicit winner-basin projection error", error)
    print("Explicit coefficient in the balanced reassignment lower bound", gain)
    exterior, core_tail = verify_core_budget()
    print("B17 exterior coefficient", exterior)
    print("B17 relative Hermite tail", core_tail)
