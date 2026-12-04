#!/usr/bin/env python3
"""Replay the complete near-one comparison using the unpriced coarse entrance."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_affine_seed_launch as old
from check_three_cell_near_one_coarse_bypass import check_entrance, check_weighted_packing

ts, aa, early, na, tw = old.ts, old.aa, old.early, old.na, old.tw
ten, revise_once = old.ten, old.revise_once

N = 488
D_UPPER = F(201, 100)*ten(-146)
D_ROOT = F(142, 100)*ten(-73)
DENSITY = F(1, 16384)
R_LAUNCH = F(401, 100)*ten(330)
NEAR, FAR = F(11, 10)*ten(-62), 5*ten(-41)
XI_NEAR, ALPHA_NEAR = F(32, 10)*ten(-14), F(23, 10)*ten(-5)
XI_BINARY = 4*ten(-11)
XI_LAUNCH = ten(-46)


def check_phase_parameters(e):
    """Retain the actual near center cap and check the annular ternary fit."""
    assert XI_NEAR < DENSITY*ALPHA_NEAR**2
    assert F(1,10240)-(2+F(1,1024))*ALPHA_NEAR > F(1,20000)
    assert (F(1,10)-F(1,100))/1024-2*ALPHA_NEAR > F(1,25000)
    assert 4*ALPHA_NEAR < 1 and ALPHA_NEAR*ten(203)>4
    M_near = F(51,100)
    assert 6*ten(-20)*F(22,7)+F(15,100)*F(22,7)**2/(M_near+2)**2 < 1
    assert F(1,2)+16*NEAR+8*ten(-6)*NEAR < M_near
    assert XI_BINARY < DENSITY/100**2

    alpha = ten(-20)
    lam_launch = (XI_LAUNCH/256)**2/(2*ten(20))
    assert XI_LAUNCH < DENSITY*alpha**2 and alpha*R_LAUNCH > 4
    assert ten(44)/(16*R_LAUNCH)**2 < lam_launch**5
    assert (16*e*R_LAUNCH)*(1+67*101)*2053**2 < lam_launch
    assert (16*e*R_LAUNCH)*2053*102 < ten(-12)
    assert e*(8*R_LAUNCH+1)*4 < ten(-14)
    assert 2*e*R_LAUNCH < ten(-55)*XI_LAUNCH**2

    packing_slack = D_UPPER-ten(331)*e
    assert packing_slack > 0 and packing_slack**2 > 4*ten(196)*e
    assert D_UPPER < D_ROOT**2
    assert 2300**2 > 320/DENSITY and 16*e < 2300*D_ROOT


def coarse_binary_support(e):
    """The factored SL2 support and anchored seed, at the larger noise."""
    radius, slope, half_cut = ten(55), ten(-3), ten(4)
    parameter = 100*(4*radius+1)
    support = ten(80)*parameter**4/slope**4
    upper = 3*ten(322)
    assert support < upper and e*upper < ten(-20)
    assert e*ten(25)*101*(parameter+1)**2 < 1
    assert radius > 4*aa.BINARY_SCALE
    g = 9*ten(-10)
    exp_step = F(9,4)
    exp_sum = sum(exp_step**j/factorial(j) for j in range(18))
    exp_tail = exp_step**18/(factorial(18)*(1-exp_step/19))
    assert exp_sum+exp_tail < 10
    coefficient = 65536*F(22,7)*ten(32)/g**2
    coefficient *= 4*ten(7)+(2*ten(47)/g**2)*(e*upper)**3
    assert coefficient < ten(64)

    residual = ten(-484)
    tail = (radius+1)*factorial(6)/(radius**2/2)**6
    forcing = 2*(50*e+e**2*(radius+radius*slope+F(3,4))+tail)
    assert forcing < residual
    root = 3*ten(-31)
    assert F(4,5)*slope**2/radius+8*residual*slope*radius < root**2
    assert (1-(1+slope**2)/8)/(2*F(22,7)) > F(1,8)
    assert 1+slope**2 < F(101,100)**2
    assert 1/(2*F(22,7)) > F(39,100)**2
    assert F(101,100)*(residual/F(39,100)+(4+8*F(9,4))*root+4*slope*ten(-100)) < 50*root
    M = 3*half_cut
    assert 174**2 > M and 347**2 > 4*M+1
    area = 6*half_cut*(4*174+M*(8*347+50))*root
    assert area < F(16, 10)*ten(-18) < 18*ten(-27)*half_cut**2
    assert 2*slope < F(1,100)
    assert 1-6*slope-10*F(1,100) > F(1,2)
    assert F(1,10)-4*F(1,100) > F(1,20)
    return upper


def check_pinning():
    e = ten(-N)
    check_phase_parameters(e)
    support = coarse_binary_support(e)
    early.check_physical_densities(NEAR, FAR)
    comparison = early.check_earlier_cutoff()

    patch_check = old.build_function(
        aa, "check_patches",
        [("ten(-128)", "ten(-44)"), ("ten(-2)), (FAR_PATCH", "F(13,100)), (FAR_PATCH"),
         ("alpha = ten(-5)", "alpha = F(23,10)*ten(-5)"),
         ("(F(1, 10) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 20000)",
          "(F(1, 10) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 25000)")],
        {"NEAR_PATCH": NEAR, "FAR_PATCH": FAR, "COARSE_DENSITY": DENSITY,
         "CHART_SCALE": ten(324)},
    )
    local_chart_check = old.build_function(
        aa, "check_local_chart", [("16 * 20000**2", "16 * 25000**2")],
        {"CHART_SCALE": ten(324), "ARM": ten(329), "OBSERVATION_RADIUS": ten(330),
         "FAR_PATCH": FAR},
    )
    launch_edits = (
        ("(3 * ten(133))**2 * e <= mismatch**2", "(2 * ten(98))**2 * e <= mismatch**2"),
        ("(3 * ten(133))**2 * e < root_mismatch**4", "(2 * ten(98))**2 * e < root_mismatch**4"),
        ("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(320)"),
        ("2 * e * LAUNCH_RADIUS <= ten(-163)", "2 * e * LAUNCH_RADIUS <= ten(-147)"),
        ("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)"),
        ("4 * e * upper_binary_scale * 40**2 * (456 * 10**8 + 67 * 101)",
         "4 * e * upper_binary_scale * 40**2 * (1 + 67 * 101)"),
        ("16 * NEAR_PATCH * (456 * 10**8 + 67 * 101)",
         "16 * NEAR_PATCH * (1 + 67*(1+F(51,100)))"),
        ("2 * ten(7) * root_mismatch", "2300 * root_mismatch"),
        ("320 / COARSE_DENSITY", "320 * 16384"),
        ("derivative_bound = 12000 + 402 + 3000 * 80**2", "derivative_bound = 2"),
        ("score_bound = 4 * ten(5)", "score_bound = 61"),
        ("assert 4 * 60 + 5 + 60 * 80**2 < score_bound", "assert 60/(1-e**2/4)<score_bound"),
        ("1100 * score_bound", "432 * score_bound"),
        ("819200 * ten(-266)", "122 * ten(-181)"),
        ("(F(3, 2) * ten(5) * variation / 2) * e", "F(5,8)*variation*e"),
    )
    marker = '    routine+="    return pivot,price\\n"'
    replacements = "    for old,new in LAUNCH_EDITS:\n        routine=revise_once(routine,old,new)\n"
    composition = getsource(ts.check_composition)
    for before, after in (
        ("(3*ten(133))**2*e<mismatch**2", "(2*ten(98))**2*e<mismatch**2"),
        ("R=F(401,100)*ten(469)", "R=R_LAUNCH"),
        (marker, replacements+marker),
        (tw.OLD_WEIGHT, na.QUADRATIC_TANGENTIAL_WEIGHT),
        ("root_E_loc=ten(-300)", "root_E_loc=ten(-270)"),
        (tw.OLD_PINNING, na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(499)")),
        (early.OLD_HEIGHT, early.CROSSING_FIT_HEIGHT),
        ("E=200*slope**2/R+slope*(e*R+R**2*q)",
         "E=200*slope**2/R+slope*(3*e*(pivot+2*e*R)*R+4*R**2*q)"),
        ("A=24*H**2/taper+48*lam*H*(taper+2*D)",
         "K=2*((nu+2*eta*(H+D))**2+2*eta)\n"
         "    A=24*H**2/taper+30*nu*H*(taper+2*D)+36*K*(H+D)**2*(taper+2*D)"),
    ):
        composition = revise_once(composition, before, after)
    composition += "\n    return root_pin,target,2*A,H\n"
    scope = vars(ts).copy()
    scope.update(R_LAUNCH=R_LAUNCH, LAUNCH_EDITS=launch_edits)
    exec(compile(composition, "<unpriced entrance and scaled chart>", "exec"), scope)

    def substituted_support(user_width, user_slope):
        assert (user_width, user_slope) in (
            (10*aa.BINARY_SCALE, 2*aa.CHART_SEED),
            (4*aa.BINARY_SCALE, 2*ten(-27)),
        )
        return support

    def verified_entrance(noise):
        assert noise == e

    def verified_packing(noise, decade):
        assert noise == e and decade == N

    with patch.multiple(
        aa, check_patches=patch_check, check_local_chart=local_chart_check,
        check_coarse_start=verified_entrance,
        check_sharp_packing=verified_packing, NEAR_PATCH=NEAR,
        CHART_SCALE=ten(324), ARM=ten(329), OBSERVATION_RADIUS=ten(330),
        BINARY_XI=XI_BINARY, COARSE_DENSITY=DENSITY,
        collar_support=substituted_support,
    ):
        root_pin, target, total_annular, shell_height = scope["check_composition"](
            N, D_UPPER, D_ROOT, FAR, ten(8), 0
        )
    assert root_pin < F(2,1000)*target
    assert total_annular < ten(-220)*target**2
    assert (target-root_pin)**2 > total_annular
    assert shell_height < ten(-160)
    print("New chart coefficients:", comparison["relative_core_lower"],
          comparison["relative_exterior_lower"])
    print("Pinning coefficient / fit tolerance < 1/500.")
    print("Complete added noise range: 1e-530 < e <= 1e-488.")


def main():
    check_entrance()
    check_weighted_packing()
    check_pinning()


if __name__ == "__main__":
    main()
