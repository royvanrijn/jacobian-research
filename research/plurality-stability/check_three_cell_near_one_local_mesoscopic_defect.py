#!/usr/bin/env python3
"""Replay the complete near-one comparison using the unpriced coarse entrance and quadratic support."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_affine_seed_launch as old
from check_three_cell_near_one_coarse_bypass import check_entrance, check_weighted_packing

ts, aa, early, na, tw = old.ts, old.aa, old.early, old.na, old.tw
ten, revise_once = old.ten, old.revise_once

N = 375
D_UPPER = F(317, 100)*ten(-134)
D_ROOT = F(179, 100)*ten(-67)
DENSITY = F(1, 16384)
R_LAUNCH = F(401, 100)*ten(210)
NEAR, FAR = 2*ten(-56), 6*ten(-35)
XI_NEAR, ALPHA_NEAR = F(32, 10)*ten(-14), F(23, 10)*ten(-5)
XI_BINARY = 6*ten(-9)
XI_LAUNCH = 6*ten(-45)



def exp_upper(x, n):
    tail = x**n/(factorial(n)*(1-x/(n+1)))
    return sum(x**j/factorial(j) for j in range(n))+tail


def check_seam(xi):
    """Transverse exit bounds, grazing cap geometry, and the MF7 loss."""
    epsilon = xi/256
    assert 0 < epsilon <= 1
    lam = epsilon**2/(2*ten(13))
    u = epsilon/ten(6)
    w = lam*u/100
    trace = lam/ten(11)
    assert u < F(1,100)
    assert F(1)-2*u**2 > F(99,100)**2
    assert F(86,100)**2 < F(3,4)
    assert F(86,100)*F(99,100)-u/2 > F(8,10)
    assert 2*u+u**2 < 3*u
    assert F(16,10)-2*u > F(3,2)
    assert 2*F(22,7) < 10
    assert 20*2049*u < epsilon/16
    assert 2*u < epsilon/16
    assert 48*w/u < lam
    assert (6015000*trace+180*w)/lam < F(1,1000)
    assert 14000000*4100*200*lam < epsilon**2
    assert 4*200*30800*2053*lam < (epsilon/8)**2

def check_second_packing():
    """Replay the larger DP3 blend tolerance and the PSR4 common clocks."""
    from check_three_cell_near_one_coarse_bypass import check_model_fit
    e = ten(-N)
    scale = ten(48)
    xi = 6*ten(-7)
    check_seam(xi)
    length = ten(-57)
    fitted = getsource(check_model_fit)
    fitted = revise_once(fitted, "(xi/256)**2/(2*ten(20))",
                         "(xi/256)**2/(2*ten(13))")
    fitted = revise_once(fitted, "seam = model_tolerance**2/ten(8)",
                         "seam = model_tolerance*(xi/256)/ten(8)")
    fitted = revise_once(fitted, "assert (48**2)*K*seam < model_tolerance**2",
                         "assert 48*seam/((xi/256)/ten(6)) < model_tolerance")
    fitted = revise_once(fitted, "assert model_tolerance < ten(-40)",
                         "assert model_tolerance < ten(-30)")
    fitted = revise_once(fitted, "factorial(100)/(delta*exponent**100)",
                         "factorial(200)/(delta*exponent**200)")
    import check_three_cell_near_one_coarse_bypass as bypass
    scope = vars(bypass).copy()
    scope.update(ALPHA=F(1,10))
    exec(compile(fitted,"<larger blend model tolerance>","exec"),scope)
    scope["check_model_fit"](N, 488, xi, scale, length, 456*ten(8), ten(-14))
    assert scale**2 == ten(96)
    assert ten(9)/length**2 == ten(123)
    blend_coefficient=4*scale**2
    assert 40*blend_coefficient+10+40+8+200*5 < 2*ten(98)
    assert 2*ten(98)*e*(1+ten(123)*ten(-8))<F(1,2)
    assert (4**2*(N+1))<79**2
    assert exp_upper(F(5),40)<150
    assert 80*150 <= 12*ten(3)
    assert (12*ten(3))**90 < ten(N)
    # Derivative in n of log[(4sqrt(n+1)+1/16) exp(sqrt(n+1)/4)].
    assert 1/F(2*(N+1))+1/F(8*19)<F(1,90)
    assert exp_upper(F(1,1),20)<10
    assert F(160,3)*ten(-(N+1))<1
    assert 8*2*ten(98)+2400*ten(6) < 2*ten(99)
    # Direct d(A,B) term relative to sqrt(e); 1e5 e^.49 is < 1.
    assert ten(450) < ten(44*N)
    assert 2*ten(106)<(5*ten(53)-1)**2
    slack=D_UPPER-25*ten(229)*e
    assert slack>0 and slack**2 > ten(108)*e
    assert D_UPPER < D_ROOT**2
    print(f"Improved weighted blend packing holds in noise decades [{N},488].")


def check_quadratic_support(e, parameter, support):
    """QS2–QS4 transport, adjacent cell factors, and endpoint bounds."""
    g = 9*ten(-10)
    p = F(22,7)
    assert (1-F(1,8))/(4*p)>F(1,16)
    assert F(101,100)*4<5
    assert 2*(4*ten(55))/parameter<=F(2,100)
    assert 10**93<=support and 10**34*parameter**2<=support
    guard=ten(-20)
    assert e*support<guard
    B=4*ten(7)+(F(3,2)*ten(47)/g**2)*guard**3
    assert B<4019*ten(4)
    assert 256*12*p*B/4<ten(11)
    assert (5*parameter)**2*ten(11)/support<(8*ten(-8))**3
    assert ten(64)/support<ten(-7)**4
    assert 8*ten(-8)+2*ten(-7)<3*ten(-7)
    assert F(101,100)*(1-(3*ten(-7))**2/2)>1
    assert 3*ten(-7)/(1-(3*ten(-7))**2/2)<2*ten(-6)
    assert F(42,10)*(1+2*ten(-6))<5
    assert 2*e*103*support<ten(-12) and e*103<ten(-33)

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
    # All ternary chart centers are actual triples; the first two-sided
    # coarse transfer places each within twice the near phase depth.
    center=8*ten(-6)*NEAR
    length=16*NEAR
    h=2053*length
    assert (center+h)*h < F(1,100)
    assert 3*h < ten(-12)
    factor=6*F(22,7)*ten(-20)+F(3,2)*ten(23)*F(22,7)**2*h**2
    factor+=67*(center+h+e)
    assert factor < ten(-17)
    assert length*2053**2*ten(-17) < (XI_NEAR/256)**2/(2*ten(20))
    # Every binary collar center used by the MF8 transfer is in B_15.
    assert F(14028,1000)+16*FAR+FAR/10000 < 15

    alpha = ten(-20)
    lam_launch = (XI_LAUNCH/256)**2/(2*ten(20))
    assert XI_LAUNCH < DENSITY*alpha**2 and alpha*R_LAUNCH > 4
    delta=1/(16*R_LAUNCH)
    trace=lam_launch/ten(11)
    u_launch=(XI_LAUNCH/256)/ten(6)
    seam=lam_launch*u_launch/100
    exponent=seam**2/(2*delta**2)
    assert delta<=trace/100
    assert 48*seam/u_launch<lam_launch
    assert 4*F(22,7)*2053**2*factorial(600)/(delta*exponent**600)<lam_launch
    assert (16*e*R_LAUNCH)*(1+67*101)*2053**2 < lam_launch
    assert (16*e*R_LAUNCH)*2053*102 < ten(-12)
    assert e*(8*R_LAUNCH+1)*4 < ten(-14)
    assert 2*e*R_LAUNCH < ten(-55)*XI_LAUNCH**2

    assert D_UPPER < D_ROOT**2
    assert 2300**2 > 320/DENSITY and 16*e < 2300*D_ROOT


def coarse_binary_support(e):
    """The factored SL2 support and anchored seed, at the larger noise."""
    radius, slope, half_cut = ten(55), ten(-3), ten(4)
    parameter = 100*(4*radius+1)
    support = max(ten(93),ten(34)*parameter**2)
    upper = 2*ten(149)
    check_quadratic_support(e, parameter, support)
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

    residual = ten(-371)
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
         "CHART_SCALE": ten(150)},
    )
    local_chart_check = old.build_function(
        aa, "check_local_chart", [("16 * 20000**2", "16 * 25000**2")],
        {"CHART_SCALE": ten(150), "ARM": ten(209), "OBSERVATION_RADIUS": ten(210),
         "FAR_PATCH": FAR},
    )
    launch_edits = (
        ("(3 * ten(133))**2 * e <= mismatch**2", "(ten(54))**2 * e <= mismatch**2"),
        ("(3 * ten(133))**2 * e < root_mismatch**4", "(ten(54))**2 * e < root_mismatch**4"),
        ("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(210)"),
        ("2 * e * LAUNCH_RADIUS <= ten(-163)", "2 * e * LAUNCH_RADIUS <= ten(-144)"),
        ("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)"),
        ("4 * e * upper_binary_scale * 40**2 * (456 * 10**8 + 67 * 101)",
         "4 * e * upper_binary_scale * 40**2 * (1 + 67 * 16)"),
        ("16 * NEAR_PATCH * (456 * 10**8 + 67 * 101)",
         "16 * NEAR_PATCH * ten(-17)"),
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
        ("(3*ten(133))**2*e<mismatch**2", "(ten(54))**2*e<mismatch**2"),
        ("R=F(401,100)*ten(469)", "R=R_LAUNCH"),
        (marker, replacements+marker),
        (tw.OLD_WEIGHT, na.QUADRATIC_TANGENTIAL_WEIGHT),
        ("root_E_loc=ten(-300)", "root_E_loc=ten(-210)"),
        (tw.OLD_PINNING, na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(319)")),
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
        CHART_SCALE=ten(150), ARM=ten(209), OBSERVATION_RADIUS=ten(210),
        BINARY_XI=XI_BINARY, COARSE_DENSITY=DENSITY,
        collar_support=substituted_support,
    ):
        root_pin, target, total_annular, shell_height = scope["check_composition"](
            N, D_UPPER, D_ROOT, FAR, ten(8), 0
        )
    assert root_pin < F(2,1000)*target
    assert total_annular < ten(-220)*target**2
    assert (target-root_pin)**2 > total_annular
    assert shell_height < ten(-185)
    print("New chart coefficients:", comparison["relative_core_lower"],
          comparison["relative_exterior_lower"])
    print("Pinning coefficient / fit tolerance < 1/500.")
    print("Complete added noise range: 1e-389 < e <= 1e-375.")


def main():
    check_entrance()
    check_second_packing()
    check_pinning()


if __name__ == "__main__":
    main()
