#!/usr/bin/env python3
"""Replay the rate-uniform curvature and radial turn constants."""
from flint import arb, ctx

ctx.prec = 100


def main():
    pi = arb.pi()
    padding = arb(73) / 500
    kappa = arb(1) / 38
    log_factor = 2 * (4 * arb(2).log() - arb(5) / 2)
    assert log_factor > arb(68) / 125
    assert pi * (arb(9) / 10) / 2 > arb(2).log()
    assert (arb(19) / 100).sqrt() / 3 < padding
    for radius, sheet_scale in ((arb(2), 19), (arb(17) / 5, 32)):
        exponential = (arb(1) / 9 + kappa * (radius + padding) ** 2).exp()
        assert exponential < 2
        a_upper = (pi * exponential / 2).exp() - 1
        assert 3 * a_upper < sheet_scale
    assert (arb(8) / 9).sqrt() * (pi / 12).cos() - (pi / 12).sin() / 3 > arb(4) / 5

    for radius, width, length, missing in (
        (arb(2), arb(1) / 10, arb(3), arb(0)),
        (arb(17) / 5, arb(1) / 10, arb(7), arb(0)),
        (arb(2), arb(17) / 100, arb(4), arb(0)),
        (arb(7) / 3, arb(1) / 10, arb(4), arb(0)),
        (arb(2), arb(1) / 10, arb(4), arb(1) / 20),
    ):
        for index in range(100):
            left = arb(9) / 10 + arb(index) / 1000
            right = left + arb(1) / 1000
            tail_parameter = length * left.sqrt()
            one_minus_exp = 1 - (-tail_parameter**2 / 2).exp()
            triangular_mass = (
                1 - (tail_parameter / arb(2).sqrt()).erfc()
                - (2 / pi).sqrt() * one_minus_exp / tail_parameter
            )
            decay = (-(1-left)*radius**2/(2*(1+left)) - 2*right*width**2).exp()
            film_bound = 3 * decay * (triangular_mass-2*missing) / (
                2*right.sqrt()*(1-missing)
            )
            assert film_bound > 1, (radius, width, length, missing, index, film_bound)
        print("Projected multiplicity excluded in 100 rate slabs:", radius, width, length, missing)

    def verify_radius_band(last, target):
        margins = []
        for j in range(50, last):
            radius_lower = arb(j) / 100
            radius_upper = arb(j + 1) / 100
            outer_radius = radius_upper + padding
            density_lower = (-outer_radius**2 / 2).exp() / (2 * pi)
            exponent_upper = pi / 2 * (arb(1) / 9 + kappa * outer_radius**2).exp()
            a_upper = exponent_upper.exp() - 1
            denominator = a_upper * (outer_radius * a_upper + padding)
            gain = (
                log_factor * density_lower * radius_lower**3
                * (arb(81) / 100) / 9 / denominator
            )
            assert gain > target, (j, gain)
            margins.append(gain)
        return min(margins, key=lambda x: float(x.mid()))

    inner_margin = verify_radius_band(200, arb(4) / 100000)
    outer_margin = verify_radius_band(340, arb(13) / 10000000)
    print("r in [.90,1), R in [.50,2]: minimum lower-bound formula", inner_margin)
    print("r in [.90,1), R in [.50,3.40]: minimum lower-bound formula", outer_margin)
    print("The one-tag total curvature bound is below 2 pi on both bands.")


if __name__ == "__main__":
    main()
