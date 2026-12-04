#!/usr/bin/env python3
"""Replay the complete density-assisted near-one cutoff."""
from argparse import ArgumentParser
from fractions import Fraction as F
from inspect import getsource
from math import factorial

import check_three_cell_near_one_affine_seed_launch as previous

ten = previous.ten
revise_once = previous.revise_once

NOISE_EXPONENT = 590
MISMATCH_UPPER = F(201, 100) * ten(-194)
MISMATCH_ROOT_UPPER = F(142, 100) * ten(-97)


def check_price_constants():
    """Verify the smaller finite-displacement cutoff in CF4."""
    assert 4 * 60 + 5 + 60 * 46**2 < 13 * ten(4)
    assert 12000 + 402 + 3000 * 46**2 < 2 * ten(7)
    lower = sum(F(7, 3)**j / factorial(j) for j in range(9))
    assert lower > 10
    assert F(46**2, 8) > 113 * F(7, 3)

    # This comparison assumes the separately proved weighted packing bound.
    noise = ten(-NOISE_EXPONENT)
    packing_slack = MISMATCH_UPPER - ten(359)*noise
    assert packing_slack > 0
    assert packing_slack**2 > 4*ten(202)*noise
    assert MISMATCH_UPPER < MISMATCH_ROOT_UPPER**2


def check_pin_given_d():
    """Check all steps after a mismatch of at most MISMATCH_UPPER."""
    check_price_constants()
    source = getsource(previous.main)
    for old, new in (
        ("e = ten(-650)", "e = ten(-NOISE_EXPONENT)"),
        ("mismatch = F(11, 10) * ten(-186)", "mismatch = MISMATCH_UPPER"),
        ("650, mismatch, 2 * ten(-93), far_patch, ten(8), 0",
         "NOISE_EXPONENT, mismatch, MISMATCH_ROOT_UPPER, far_patch, ten(8), 0"),
        ('("R=F(401,100)*ten(469)", "R=F(401,100)*ten(411)"),',
         '("R=F(401,100)*ten(469)", "R=F(401,100)*ten(411)"),\n'
         '        ("(3*ten(133))**2*e<mismatch**2", "(2*ten(101))**2*e<mismatch**2"),'),
        ('("ten(-23) / 256","ten(-22) / 256")',
         '("ten(-23) / 256","ten(-22) / 256"),\n'
         '        ("3 * ten(133)","2 * ten(101)"),\n'
         '        ("80**2","46**2"),\n'
         '        ("4 * ten(5)","13 * ten(4)"),\n'
         '        ("819200 * ten(-266)","819200 * ten(-113)")'),
        ("check_sharp_packing=packing_check", "check_sharp_packing=preverified_input"),
        ("assert root_pin < ten(-27) * target", "assert root_pin < F(35, 100) * target"),
        ("assert total_annular < ten(-450) * target**2", "assert total_annular < ten(-380) * target**2"),
        ("assert shell_height < ten(-295)", "assert shell_height < 7 * ten(-243)"),
    ):
        source = revise_once(source, old, new)

    # The affine seed proof remains valid with this larger forcing bound.
    seed_source = revise_once(
        getsource(previous.coarse_binary_support), "derivative_residual = ten(-646)",
        "derivative_residual = ten(-586)",
    )
    scope = vars(previous).copy()
    scope.update(NOISE_EXPONENT=NOISE_EXPONENT, MISMATCH_UPPER=MISMATCH_UPPER,
                 MISMATCH_ROOT_UPPER=MISMATCH_ROOT_UPPER)

    def preverified_input(e, n):
        assert n == NOISE_EXPONENT and e == ten(-NOISE_EXPONENT)
        print("Using the stated weighted-packing input inequality.")

    scope["preverified_input"] = preverified_input
    exec(compile(seed_source + "\n" + source, "<density-scoped pinning>", "exec"), scope)
    scope["main"]()
    print("Pinning coefficient / fit tolerance < 35/100.")


def main():
    parser = ArgumentParser()
    parser.add_argument("--pinning-only", action="store_true", help="Assume the weighted-packing bound.")
    args = parser.parse_args()
    if args.pinning_only:
        print("Conditional replay given the stated weighted-packing bound.")
    else:
        from check_three_cell_near_one_density_packing import check_packing
        check_packing(n_min=NOISE_EXPONENT, n_max=650)
    check_pin_given_d()


if __name__ == "__main__":
    main()
