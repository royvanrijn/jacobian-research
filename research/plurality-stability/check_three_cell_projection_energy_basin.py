#!/usr/bin/env python3
"""Directed scalar margins for the exact-kernel energy basin and compact core."""

from fractions import Fraction

from flint import arb, ctx


def enclosure(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def feature_bound(rate):
    alpha = rate / (2 * (1 + rate))
    beta = (1 - 4 * alpha) / 2
    phi_zero = (2 * arb.pi()).rsqrt()
    shallow = 2 * (2 * alpha).exp() / (1 - rate**2)
    shallow *= 120 * phi_zero / (1 - 4 * alpha).sqrt()
    return shallow, beta


def common_guards():
    lower, upper = enclosure("9/10"), enclosure("19/20")
    phi_zero = (2 * arb.pi()).rsqrt()
    h_max = enclosure("1/10000")
    alpha = upper / (2 * (1 + upper))
    sigma_min = (1 - upper**2).sqrt()
    normal_threshold = 2 * upper * h_max / sigma_min
    normal_floor = lower / (1 - lower**2).sqrt() * phi_zero
    assert normal_floor * (-normal_threshold**2 / 2).exp() > enclosure("4/5")
    assert 2 * lower / (1 - lower**2).sqrt() > 4
    assert phi_zero * enclosure("-1/2").exp() > enclosure("1/5")
    assert upper * arb(2).sqrt() / (1 - upper**2) < 20
    assert (2 / arb.pi()).sqrt() / sigma_min < 3
    assert phi_zero / (1 - lower**2).sqrt() > enclosure("1/2")

    diagonal_bound = (2 * alpha * arb(4) / 3 * h_max**2).exp() / (lower * (1 - upper**2))
    assert diagonal_bound.sqrt() < 4
    derivative_bound = ((1 - upper**2)**-2
                        + h_max**2 / (lower * (1 - upper**2))) * (2 * alpha * h_max**2).exp()
    assert derivative_bound.sqrt() < 11
    mass_bound = (12 * phi_zero * arb(39).sqrt() * enclosure("5/4")).sqrt()
    assert 11 * arb(2).sqrt() * mass_bound < 100
    assert arb(2).sqrt() * 4 * 3 < 18
    assert arb(2).sqrt() * 7 * 4 * (4 * alpha).exp() < 120
    assert 60 * arb(3).sqrt() < 110


def verify_band(upper, depth, gap, exponent, radius, degree):
    b, h, eta = map(enclosure, (upper, depth, gap))
    mismatch = arb(10)**(-exponent)
    ell = 3 / (2 * (2 * arb.pi()).sqrt())
    assert ell * (1 - b) * (1 - 1 / (3 * b)) > eta
    s = (mismatch / enclosure("9/10")).sqrt()
    error = (2 / h + 3) * s + 4 * (2 / h)**enclosure("3/4") * s.sqrt()
    error += (3 + 12 * h) * s**enclosure("1/3")
    shallow = (2 * (1 - eta) / (1 - 20 * h)).sqrt() + 100 * h
    deep = (5 / (2 * h))**(1 / (1 + b)) * mismatch**(1 / (1 + b) - enclosure("1/2"))
    norm = (shallow**2 + deep**2).sqrt() + 230 * error + 18 * s**enclosure("1/3")
    assert norm**2 < 2 - enclosure("1/200")

    core, beta = feature_bound(b)
    cut = core * (beta * (radius**2 - 1)).sqrt().erfc()
    cut += 20 * (-beta * radius**2).exp()
    assert (1 + 10000 * (core + 20)) * cut < enclosure("1/100")
    probe = enclosure("99/100")
    feature, _ = feature_bound(probe)
    hermite_tail = (feature + 20) * (b / probe)**(degree + 1)
    assert hermite_tail < enclosure("1/10000")
    assert (arb(-radius**2) / 2).exp() < mismatch / 2
    print("Band upper endpoint", upper, "interaction bound", (norm**2).upper(),
          "exterior loss", ((1 + 10000 * (core + 20)) * cut).upper(),
          "Hermite tail", hermite_tail.upper(), flush=True)


def main():
    ctx.prec = 256
    common_guards()
    verify_band("91/100", "1/12500", "17/500", 135, 36, 260)
    verify_band("19/20", "1/20000", "97/5000", 260, 50, 520)


if __name__ == "__main__":
    main()
