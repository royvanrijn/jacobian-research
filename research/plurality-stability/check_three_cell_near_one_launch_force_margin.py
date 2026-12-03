#!/usr/bin/env python3
"""Replay the area-alignment launch with the actual descending-crossing tolerance."""

from fractions import Fraction as F
from inspect import getsource

import check_three_cell_near_one_area_alignment as aa


def revise_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"An inherited launch guard changed: {old}")
    return source.replace(old, new)


def main():
    ten = aa.ten
    exponent = 868
    e = ten(-exponent)
    slope = aa.LAUNCH_SLOPE
    alpha = ten(-20)
    normalized_error = 2 * ten(-4) * slope / F(1, 100)
    assert normalized_error == slope / 50 < slope / 8
    assert slope / 400 > alpha
    chart_normal = slope / 4 + normalized_error
    assert chart_normal < slope / 3
    assert chart_normal / (1 - chart_normal**2 / 2) < slope
    assert F(1, 5) - 2*alpha - 3*alpha*slope > 0
    assert F(1, 5) + 3*alpha < F(1, 4)
    assert F(21, 5) - 3*alpha > 4
    assert alpha < F(1, 32)
    assert 4*ten(-27) < aa.BINARY_ALPHA

    aa.check_binary_support()
    aa.check_physical_chart()
    aa.check_ternary_fit()
    aa.check_coarse_start(e)
    aa.check_sharp_packing(e, exponent)

    routine = getsource(aa.check_launch)
    replacements = (
        ("mismatch = ten(-309)", "mismatch = 3 * ten(-301)"),
        ("root_mismatch = F(31, 10) * ten(-155)",
         "root_mismatch = F(11, 2) * ten(-151)"),
        ("assert force < ten(-8) * LAUNCH_SLOPE",
         "assert force < ten(-4) * LAUNCH_SLOPE"),
        ("radius_power_upper = F(3, 2) * ten(720)",
         "radius_power_upper = 3 * ten(704)"),
    )
    for old, new in replacements:
        routine = revise_once(routine, old, new)
    scope = vars(aa).copy()
    scope.update(LAUNCH_SEED=ten(-27), LAUNCH_RADIUS=F(401, 100) * ten(469))
    exec(compile(routine, "<area-alignment launch with changed constants>", "exec"), scope)
    shell_share = scope["check_launch"](e, exponent)
    assert shell_share < F(49, 50)
    print("Short force tolerance and all composition guards pass at e <= 10^-868.")
    print("Good-shell budget / target < 49/50.")


if __name__ == "__main__":
    main()
