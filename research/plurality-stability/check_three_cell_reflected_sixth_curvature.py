"""Verify a curvature bound for all anchor rows from .7824 through .80."""
from fractions import Fraction
from math import factorial
from unittest.mock import patch

from flint import arb, arb_poly, ctx

import check_three_cell_sharp_reflected_curvature as reflected

Q = Fraction
LEFT = Q(489, 625)
RIGHT = Q(4, 5)
RADIAL_BOUNDS = tuple(map(Q, ("1.90", "1.45", "1.6", "1.2", ".95", ".49")))
JOINT_FIVE = Q("7.10")


def degrees_six_only(degree_limit, scale):
    if degree_limit != 6:
        raise ValueError("The kernel contains exactly the degree-six probes")
    t = arb_poly([0, 0, scale**2 / 2])
    radial = (reflected.laguerre(3, 0, t) - arb(3)/10)**2
    for harmonic in (2, 4, 6):
        j = (6 - harmonic)//2
        ratio = reflected.RATIOS[harmonic] if harmonic < 6 else Q(1)
        probe = reflected.laguerre(j, harmonic, t)
        radial += (2 * reflected.enclose(ratio) * factorial(j)
                   / factorial(j + harmonic) * t**harmonic * probe**2)
    return [radial]


def fifth_and_sixth_bounds(u, v):
    worst_loss = arb(0)
    worst_six = arb(0)
    count = 0
    with patch.multiple(reflected, RADIAL_BOUNDS=RADIAL_BOUNDS,
                        JOINED_HEAD_BOUND=JOINT_FIVE):
        reflected.check_joint_ratio()
        start = LEFT
        while start < RIGHT:
            end = min(start + Q(1, 2000), RIGHT)
            row = reflected.head.initial_row_data(start, end)
            reflected.certify_blocks(row, u, v, 10_000)
            with patch.object(reflected.head, "hermite_heads", degrees_six_only):
                sixth, = reflected.head.head_norms(row, 6, panels=2000)
            worst_six = max(worst_six, sixth)
            for i in range(8):
                subband = (u + i*(v-u)/8).union(u + (i+1)*(v-u)/8)
                worst_loss = max(worst_loss, reflected.row_loss_cap(
                    row, subband, 3000, Q(9, 32)))
            start = end
            count += 1
    assert count == 36
    return worst_loss, worst_six


def main():
    ctx.prec = 128
    a, b = map(reflected.enclose, (LEFT, RIGHT))
    u, v = a/(1-a*a).sqrt(), b/(1-b*b).sqrt()
    assert 10*a > 7 and 3*v*v < 6
    flat = reflected.flat
    assert flat.flat_row_lower(arb(7)) > reflected.enclose(flat.EXTERIOR_FLOOR)
    # The lower row loses only through the terms with degree at most six.
    # On x=rho**2 in [5/8,16/25] the degree-six adverse coefficient is
    # increasing. Divide its derivative by 6*x*(1-x) and bound each term.
    assert 8*Q(5, 8)*(1-Q(16, 25)) > 2*(2*Q(16, 25)-1)*(8*Q(16, 25)-5)
    loss, six = fifth_and_sixth_bounds(u, v)
    assert loss < arb("2.863") and six < arb("19.16")
    x = RIGHT**2
    maximum_d6 = 6*x*x*(1-x)**2*(8*x-5)
    total = reflected.enclose(JOINT_FIVE) + loss + reflected.enclose(maximum_d6)*six
    assert total < arb("10.70")
    print("Signed loss curvature <", loss)
    print("Degree-six Gaussian transfer norm <", six)
    print("Worst degree-six multiplier", maximum_d6)
    print("Complete curvature bound <", total)


if __name__ == "__main__":
    main()
