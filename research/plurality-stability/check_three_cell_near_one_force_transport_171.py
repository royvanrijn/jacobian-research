#!/usr/bin/env python3
"""Replay the binary force transport and its composed e=10^-171 endpoint."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_short_launch_172 as previous
import check_three_cell_unpriced_gradient_clock_172 as entrance
from check_three_cell_near_one_relative_curvature import (
    RELATIVE_PINNING,
    RELATIVE_WEIGHT,
    check_constants,
)

ten = previous.ten
revise_once = previous.revise_once
N = 171
PACKING_CUTOFF = 100
FAR_DEPTH = F(307, 100)*ten(-30)
SQRT_NOISE_UPPER = F(317, 100)*ten(-86)
SCALES = dict(
    N=N,
    D_UPPER=ten(-59),
    D_ROUGH=2*ten(-29),
    D_ROOT=F(32, 10)*ten(-30),
    FAR=F(655, 100)*ten(-26),
    FAR_DEPTH=FAR_DEPTH,
    WIDE_OBSERVATION=F(113, 100)*ten(-16),
    PACK_LENGTH=F(13, 10)*ten(-43),
    PIVOT_MAX=F(83, 10)*ten(28)*SQRT_NOISE_UPPER,
    LAUNCH=3*ten(114),
    ARM=F(55, 10)*ten(112),
    OBSERVATION=5*ten(113),
    CHART_SCALE=2*ten(94),
    XI_LAUNCH=ten(-28),
    XI_BINARY=2*ten(-6),
)
SCALES["COUNT"] = 900/SCALES["PACK_LENGTH"]**2


def exp_tail(exponent, order):
    """Use e^-v <= k!/v^k for v>0."""
    return factorial(order)/exponent**order


def check_binary_transport(e):
    """Numerical hypotheses and force margins for the short-cut transport."""
    b, small_width, U = ten(36), ten(24), ten(93)
    T, small_T = 100*(b+1), 100*(small_width+1)
    largest_e = ten(-160)
    assert e <= largest_e
    M = 16
    price = 2*ten(56)*largest_e**2
    H = F(128)
    L = small_width/4
    lip = 2*ten(-6)

    # Recenter the small QS1 squares and retain the one-fill bound.
    assert 3*T+4*U < 8*U and 40*T < 4*U
    assert 10**34*small_T**2 <= U
    assert largest_e*U < ten(-20)
    assert largest_e*ten(25)*(M+1)*(T+1)**2 < 1
    assert largest_e*(M+2) < ten(-33)
    assert 2*largest_e*(M+2)*U < ten(-12)
    assert 10*previous.BINARY_SCALE < b
    assert 3*H < L

    # AF5, AF23 and AF24 in the short graph centered at an actual tie.
    height = lip*L
    agreement = L
    tail = exp_tail(agreement**2/2, 4)
    eps1 = F(1001,1000)*(
        largest_e*M/2 + largest_e**2*(L/2+height/2+F(3,4)) + (agreement+1)*tail
    )
    eps0 = largest_e*M/4 + largest_e**2*(L/4+height/4+F(1,2)) + tail
    A = lip/(1+L-3*H)+(eps1+2*eps0)/F(39,100)
    assert eps1 < ten(-158) and eps0 < ten(-158)
    assert A < 9*ten(-30)
    assert F(39,100)**2*2*F(22,7) < 1
    assert F(1001,1000)**2 > 1+lip*lip

    # RF2 for the transport cut and the shorter starting cut in the launch.
    for cut in (previous.BINARY_CUT, H):
        assert 46*(9/cut+F(9,2)) < 230
        mismatch = 230*A*cut**3
        error = (
            100*mismatch + 100*largest_e*(M+1)*cut**2 + 8*cut*price
            + 1000*cut*exp_tail(cut**2/16,150)
        )
        assert error < 5*ten(-19)
        if cut == previous.BINARY_CUT:
            assert mismatch < 6*ten(-22)

    # RF1 bounds for the long pure paths with the actual half-cut depth.
    R = 2*T
    assert largest_e*(M+2)*(8*R+1) <= ten(-14)
    transport = 10**6*(
        (M+1)*(largest_e*R+largest_e*price*R**2)
        + price*R + R*exp_tail((H/2)**2/16,100)
    )
    assert transport < ten(-37)
    assert 80*largest_e*R < ten(-116)
    assert 3*5*ten(-19)+transport+ten(-116) < 2*ten(-18)
    assert 2*ten(-18) < F(3,4)*5*ten(-16)
    assert 5*ten(-16)/(1-(5*ten(-16))**2/2) < ten(-15)
    assert F(3,4)**2 < 2/F(22,7)
    print("Short cut calibrations and long binary force transports pass.")
    return 2*U


def source_replay(function, updates, scope):
    source = getsource(function)
    for old, new in updates:
        source = revise_once(source, old, new)
    exec(compile(source, f"<rebudgeted {function.__name__}>", "exec"), scope)
    return scope[function.__name__]


def check_entrance():
    scope = vars(entrance).copy()
    scope.update(ENTRANCE_N=N)
    source_replay(entrance.check_first_packing, (
        ("assert e <= ten(-172)", "assert e <= ten(-171)"),
        ("+108*ten(-86)", "+108*F(317,100)*ten(-86)"),
        ("for e<=1e-172.", "for e<=1e-171."),
    ), scope)()


def check_second_packing(scope):
    # The tail outside B_100 is below e^3 throughout the added decades.
    # exp(-5000)<10^-2000 follows from log(10)<5/2.
    assert sum(F(5,2)**j/factorial(j) for j in range(5)) > 10
    assert F(PACKING_CUTOFF**2, 2) >= 2000*F(5,2)
    assert 2000 > 3*368
    updates = (
        ('    scope=vars(bypass).copy()', (
            '    model=revise_once(model,"M, L = 10*(n_max+1), 4*(n_max+1)",'
            '"M, L = 100, 4*(n_max+1)")\n'
            '    scope=vars(bypass).copy()'
        )),
        ("M=10*(n_high+1)", "M=100"),
        ("cap=2*ten(-26)", "cap=3*ten(-25)"),
        ("d < 3e-60 and sqrt(d) < 1.8e-30", "d < 1e-59 and sqrt(d) < 3.2e-30"),
    )
    source_replay(previous.check_second_packing, updates, scope)()


def check_composed(scope):
    scope["check_binary_transport"] = check_binary_transport
    source_replay(previous.check_binary_fit, (
        ("XI_BINARY < base.DENSITY*aa.BINARY_ALPHA**2", "XI_BINARY < aa.BINARY_ALPHA**2/400"),
    ), scope)

    source = getsource(previous.check_composed)
    first = source.index("    coarse=getsource(base.coarse_binary_support)")
    last = source.index("    scope=vars(base).copy()", first)
    source = (
        source[:first]
        + '    coarse = "def coarse_binary_support(e): return check_binary_transport(e)"\n'
        + source[last:]
    )
    source = revise_once(
        source, '    exec(compile(closed_support,"<short anchored binary collar>","exec"),scope)\n',
        '    scope["check_binary_transport"] = check_binary_transport\n',
    )
    updates = (
        ("root_E_loc=4*ten(-113)", "root_E_loc=4*ten(-112)"),
        ("pivot == F(83,10)*ten(-58)", "pivot == PIVOT_MAX"),
        ("LAUNCH_RADIUS >= ten(115)", "LAUNCH_RADIUS >= ten(114)"),
        ("F(642,100)*ten(175)", "F(204,100)*ten(174)"),
        ("F(151,100)*ten(-30) if patch==FAR_PATCH", "F(307,100)*ten(-30) if patch==FAR_PATCH"),
        ("150*ten(-18)", "6*ten(-20)"),
        ("40*F(15,10)*ten(-18)", "40*6*ten(-22)"),
        ("assert XI_BINARY < DENSITY*ALPHA_BINARY**2", "assert XI_BINARY < ALPHA_BINARY**2/400"),
        ("Complete added noise range: 1e-368 < e <= 1e-172.",
         "Complete added noise range: 1e-172 < e <= 1e-171."),
    )
    for old, new in updates:
        source = revise_once(source, old, new)
    exec(compile(source, "<force-transport near-one composition>", "exec"), scope)
    e = ten(-N)
    fit_scale = max(
        e*SCALES["LAUNCH"]/10**4, SCALES["FAR"]/4096, previous.NEAR/1024,
    )
    alpha = previous.ALPHA_BINARY
    # The increased binary area allowance uses WD1 at the original depth.
    assert 16*alpha*fit_scale*102 < ten(-14)
    assert previous.BINARY_SCALE*alpha >= 4
    with patch.multiple(previous.base.na, QUADRATIC_TANGENTIAL_WEIGHT=RELATIVE_WEIGHT,
                        PRICE_ADJUSTED_PINNING=RELATIVE_PINNING):
        scope["check_composed"]()


def main():
    from check_three_cell_large_window_phase_density import main as check_density

    check_constants()
    check_density()
    check_entrance()
    scope = vars(previous).copy()
    scope.update(SCALES)
    check_second_packing(scope)
    for function, updates in (
        (previous.check_cut_geometry, ()),
        (previous.check_pressure_and_pivot,
         (("sqrt_e_cap=ten(-86)", "sqrt_e_cap=F(317,100)*ten(-86)"),)),
    ):
        source_replay(function, updates, scope)()
    check_composed(scope)


if __name__ == "__main__":
    main()
