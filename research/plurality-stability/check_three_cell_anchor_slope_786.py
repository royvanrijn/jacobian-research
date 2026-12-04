"""Directed slope at .786 and conditional reflected chord to .788."""

from fractions import Fraction
from unittest.mock import patch

from flint import arb, ctx

from check_three_cell_two_anchor_curvature import flat, initial_row_data
import check_three_cell_reflected_chord_to_786 as reflected_anchor
import check_three_cell_sharp_reflected_curvature as curvature


def profile_slope_bound(panels=10_000):
    """Bound d/dr of the gain by 1024 times the initial .786 flat-row norm."""
    anchor = Fraction(393, 500)
    r0 = arb(anchor.numerator) / anchor.denominator
    right = arb(787) / 1000
    probe = arb(7) / 8
    radial_rate = (1 - probe) / (1 + probe)
    d, kappa, row = initial_row_data(anchor, anchor)
    floor = flat.base.enclose(flat.EXTERIOR_FLOOR)
    cutoff = arb(10)
    if not (cutoff * r0 > 7 and flat.flat_row_lower(arb(7)) > floor):
        raise ValueError("The fixed exterior row floor was not verified")

    gram_integral = arb(0)
    score_ratio = arb(0)
    gram_exponent = kappa - radial_rate * d
    loss_exponent = kappa - 3 * r0**2 / 4
    physical_scale = (2 * d).sqrt()
    if not gram_exponent > 0:
        raise ValueError("The directed integrand bound uses a positive exponent")

    for index in range(panels):
        lo = cutoff * index / panels
        hi = cutoff * (index + 1) / panels
        polynomial_lower = row(lo).lower()
        if not polynomial_lower > 0:
            raise ValueError("The core row lower bound failed")
        gram_integral += (8 * d * cutoff / panels
                          * (gram_exponent * hi**2).exp() / polynomial_lower)
        score_ratio = max(score_ratio, (4 * physical_scale
            * (loss_exponent * lo.union(hi)**2).exp() / polynomial_lower).upper())

    gram_integral += (-radial_rate * d * cutoff**2).exp() / (radial_rate * floor)
    if not 3 * r0**2 * cutoff**2 / 2 > 1:
        raise ValueError("The score derivative numerator must decrease outside the core")
    exterior_ratio = (cutoff * physical_scale
                      * (-3 * r0**2 * cutoff**2 / 4).exp() / floor)
    score_ratio = max(score_ratio, exterior_ratio.upper())

    loss_bound = score_ratio * arb.pi() * (2 * arb.pi()).rsqrt() / (
        2 * (1 - right**2)**(arb(3)/2)
    )
    hermite_factor = 1 / (arb(1).exp() * r0 * (1-right/probe))
    spectral_bound = gram_integral * hermite_factor / (1-probe**2)
    total = (loss_bound + spectral_bound).upper()
    if not total < 1024:
        raise ValueError(f"The directed relative slope bound failed: {total}")
    return total


def check_next_chord():
    left, right = Fraction(393, 500), Fraction(197, 250)
    r, s = map(curvature.enclose, (left, right))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and flat.flat_row_lower(arb(7)) > curvature.enclose(flat.EXTERIOR_FLOOR)):
        raise ValueError("The exterior or high-degree curvature sign failed")
    loss = arb(0)
    with patch.multiple(curvature, RADIAL_BOUNDS=reflected_anchor.RADIAL,
                        JOINED_HEAD_BOUND=reflected_anchor.ANGULAR):
        for endpoint in (left, right):
            row = initial_row_data(endpoint, endpoint)
            curvature.certify_blocks(row, u, v, 10_000)
            for index in range(8):
                sub = (u+index*(v-u)/8).union(u+(index+1)*(v-u)/8)
                loss = max(loss, curvature.row_loss_cap(row, sub, 3000, Fraction(9, 32)))
        curvature.check_joint_ratio()
    constant = loss + curvature.enclose(reflected_anchor.ANGULAR)
    charge = constant*(v-u)**2/2
    allowance = ((arb(1)/4000).sqrt()+(arb(1)/200000).sqrt())**2
    margin = allowance-charge
    if not (constant < arb("8.880238") and margin > arb("0.0000036")):
        raise ValueError("The directed .786-to-.788 chord margin failed")
    print("Conditional .786-to-.788 chord at right reserve 1/200000",
          "charge", charge, "margin", margin, flush=True)


def main():
    ctx.prec = 100
    slope = profile_slope_bound()
    step = Fraction(1, 2**22)
    if not 1024 * step < Fraction(1, 4000):
        raise ValueError("The step exhausts the endpoint reserve")
    print("Fixed .786 normalized slope <", slope, "on [.786,.787].")
    print("Right step", step, "leaves reserve", Fraction(1, 4000)-1024*step)
    ctx.prec = 128
    check_next_chord()


if __name__ == "__main__":
    main()
