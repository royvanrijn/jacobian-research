#!/usr/bin/env python3
"""Replay the two packing steps supplying the 10^-165 regret clock."""

from fractions import Fraction as F
from math import factorial

import check_three_cell_near_one_force_transport_171 as predecessor
import check_three_cell_unpriced_gradient_clock_172 as entrance

ten = predecessor.ten
ENTRANCE_N = 165
N = 165
ENTRANCE_LENGTH = F(14, 10) * ten(-48)
PACK_LENGTH = F(76, 10) * ten(-43)
ROUNDED_PERIMETER_RATE = ten(48)
ROUNDING_MASS_RATE = 5 * ten(13)
REGRET_RATE = ten(52)


def check_entrance():
    """Check the inherited unpriced fit with recalculated packing weight."""
    scope = vars(entrance).copy()
    scope.update(ENTRANCE_N=ENTRANCE_N, ENTRANCE_LENGTH=ENTRANCE_LENGTH)
    predecessor.source_replay(entrance.check_first_packing, (
        ("assert e <= ten(-172)", "assert e <= ten(-165)"),
        ("+108*ten(-86)", "+108*F(317,100)*ten(-83)"),
        ("<F(13,10)*ten(96)", "<F(67,100)*ten(96)"),
        ("PACK_SCALE*F(13,10)*ten(96)", "PACK_SCALE*F(67,100)*ten(96)"),
        ("<F(113,100)*ten(144)", "<F(58,100)*ten(144)"),
        ("(F(113,100)*ten(144)+60)", "(F(58,100)*ten(144)+60)"),
        ("<F(227,100)*ten(144)", "<F(117,100)*ten(144)"),
        ("=F(227,100)*ten(144)*e", "=F(117,100)*ten(144)*e"),
        ("for e<=1e-172.", "for e<=1e-165."),
    ), scope)()


def check_refined_packing():
    """Check the fixed-clock two-center test and refined intrinsic count."""
    from contextlib import redirect_stdout
    from io import StringIO

    scope = vars(predecessor.previous).copy()
    scope.update(predecessor.SCALES)
    scope.update(
        N=N, PACK_LENGTH=PACK_LENGTH, COUNT=900/PACK_LENGTH**2,
        D_ROUGH=F(14, 10)*ten(-25), D_UPPER=ten(-56), D_ROOT=F(11, 10)*ten(-28),
    )
    # Only the rough coarea comparison uses the increased model tolerance.
    # The initial local model transfer keeps its original XI and guards.
    update = (
        ("cap=3*ten(-25)", "cap=4*ten(-22)"),
        ("assert 2*cap*4<ten(-23) and 4*e<ALPHA*length",
         "rough_alpha=F(2,5)\n    assert 102*rough_alpha*2*cap<ten(-14) and 16000*e<rough_alpha*length"),
        ("assert 1+witness/length+ALPHA<F(9,8)", "assert 1+witness/length+rough_alpha<F(71,50)"),
        ("assert 8*ALPHA<1 and witness<ALPHA*length",
         "assert 4*(rough_alpha+witness/length)**2<F(3,4)"),
        ("assert rough_tilt/(F(13,100)*F(9,8)*length)<1",
         "assert rough_tilt/(F(13,100)*F(71,50)*length)<1"),
        ("assert XI>rounding", "xi_rough=F(65,100)*ten(-2)\n    assert xi_rough>rounding"),
        ("rough_width=F(9,8)*length", "rough_width=F(71,50)*length"),
        ("assert witness+rough_width/16<rough_width/8",
         "witness_radius=F(12,100)*rough_width\n    assert witness+witness_radius<rough_width/8"),
        ("assert 4*e<rough_width/16", "assert 16000*e<witness_radius"),
        ("assert 17*F(9,8)*2*cap/16 < ten(-14)",
         "assert 102*F(12,100)*F(71,50)*2*cap < ten(-14)"),
        ("phase_mass=F(1,400*256)-DELTA_RATE*e/(F(13,100)*rough_width**2)",
         "phase_mass=F(12,100)**2/20-DELTA_RATE*e/(F(13,100)*rough_width**2)"),
        ("assert (XI-rounding)**2>F(9,8)**3", "assert (xi_rough-rounding)**2>F(71,50)**3"),
        ("assert XI<ALPHA**2/16384", "assert xi_rough<rough_alpha**2/20"),
        ("inv_additive<ten(-67)", "inv_additive<ten(-64)"),
    )
    check = predecessor.source_replay(predecessor.check_second_packing, (
        ("source_replay(previous.check_second_packing, updates, scope)()",
         "source_replay(previous.check_second_packing, updates + rough_rebudget, scope)()"),
    ), vars(predecessor) | {"rough_rebudget": update})
    with redirect_stdout(StringIO()):
        check(scope)
    print("Refined clock gives E_B <= 10^48 e and d(A,B) <= 5*10^13 e for e <= 10^-165.")


def check_regret_transfer():
    """Bound the integral of |x| over the rounded defect set."""
    assert F(317, 100)**2 > 10
    assert sum(F(5, 2)**j/factorial(j) for j in range(5)) > 10
    assert 2*368*F(5, 2) < 43**2
    assert ROUNDING_MASS_RATE*ten(-N) < F(1, 10)
    assert 8400*ROUNDED_PERIMETER_RATE + 44*ROUNDING_MASS_RATE < REGRET_RATE
    print("Actual L1(A) <= 10^52 e for 10^-368 < e <= 10^-165.")


def main():
    from check_three_cell_large_window_phase_density import main as check_density

    check_density()
    check_entrance()
    check_refined_packing()
    check_regret_transfer()


if __name__ == "__main__":
    main()
