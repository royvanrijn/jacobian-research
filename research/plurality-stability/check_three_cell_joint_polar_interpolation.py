#!/usr/bin/env python3
"""Directed scalar bounds for positive quadratic polar interpolation."""

from fractions import Fraction

from flint import arb, ctx


def main():
    ctx.prec = 128
    lower = arb(223) / 250
    upper = arb(23) / 25
    d = 1 - upper**2
    kappa = upper**2 / d
    mixed = upper / d
    height = arb(6)
    step = arb(1) / 100
    cutoff = arb(3) / 25
    epsilon = arb(21) / 100

    # Uniform stencil positivity for the kernel and its angular derivative.
    assert height * mixed + cutoff * kappa < 37
    assert 6 * Fraction(23, 25) / (1 - Fraction(23, 25)) == 69
    assert (37 * step / 2).exp() - 1 < epsilon
    assert 69 * step**2 / (4 * cutoff) + (
        (69**2 + kappa) * step**2 / 8 * (69 * step / 2).exp()
    ) < epsilon
    assert 1 - 4 * epsilon - epsilon**2 > 0

    # The radial Peano bounds and the Fourier coefficient bounds.
    phi_zero = 1 / (2 * arb.pi()).sqrt()
    g = 3 * step**3 / 128 * (step**2 / 2).exp()
    assert step**3 / 48 * (height * step).exp() < g
    third = kappa**(arb(3) / 2) * phi_zero * (8 * (-arb(3) / 2).exp() + 2)
    cross = 6 * (kappa + mixed)**3
    tail = (-height**2 / 2).exp()
    growth = (upper * arb(1).cosh() - upper**2) / d * height**2
    assert growth < 135
    angular = 9 / d * (arb(135 - 181)).exp()
    error = 2 * g * third + g**2 * cross + 2 * tail + 2 * angular
    assert error < arb(1) / 10**6

    # Rate derivative of the same interpolated kernel and assignment moments.
    density_score = (2 / d + 4 * upper**2 / d**2).sqrt()
    log_mixed_rate = 1 / lower + 2 * mixed
    kappa_rate = 2 * kappa / (lower * d)
    assert density_score < 13 and log_mixed_rate < 14 and kappa_rate < 90
    assert kappa.sqrt() * arb(10395)**(arb(1) / 12) < 7
    assert arb(8)**(arb(1) / 4) < 2
    assert mixed < 6 and kappa < 6
    third_rate = kappa**(arb(3) / 2) * (
        3 / (lower * d) * arb(6).sqrt()
        + 3 * arb(2).sqrt() * (arb.pi() / (2 * d)).sqrt()
        + 3 * mixed * arb(10).sqrt()
        + arb(6).sqrt() * density_score
    )
    assert third_rate < 2100

    h3_norm = 7**3 + 3 * 6 * 7
    h2_norm = 7**2 + 6
    score_rate_norm = 14 * 7 + 6 * 2
    h3_rate_norm = 3 * h2_norm * score_rate_norm + 3 * 90 * 7
    h2_rate_norm = 2 * 7 * score_rate_norm + 90
    cross_norm = h3_norm**2 + 9 * 6 * h2_norm**2 + 18 * 6**2 * 7**2 + 6 * 6**3
    cross_rate = (
        cross_norm * 13 + 2 * h3_norm * h3_rate_norm
        + 9 * 6 * (14 * h2_norm**2 + 2 * h2_norm * h2_rate_norm)
        + 18 * 6**2 * (28 * 7**2 + 2 * 7 * score_rate_norm)
        + 18 * 14 * 6**3
    )
    assert cross_rate < 40_000_000
    assert 1 / d.sqrt() < 3
    rate_tail = 2 * (3 * (height + 1 / height) + 12) * tail
    # In the angular series, |m|>180. The derivative of I_m uses m±1.
    angular_rate = angular * (
        2 * mixed + kappa_rate * height**2
        + 14 * mixed * height**2 * (arb(1).exp() + (-arb(1)).exp()) / 2
    )
    rate_error = 2 * g * third_rate + g**2 * cross_rate + rate_tail + 2 * angular_rate
    assert rate_error < arb(1) / 10**4
    print("Joint polar value error", error.upper().str(10))
    print("Joint polar derivative error", rate_error.upper().str(10))


if __name__ == "__main__":
    main()
