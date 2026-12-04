#!/usr/bin/env python3
"""Replay the refined coarse entrance and factored binary support."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial, isqrt
import check_three_cell_near_one_density_packing as packing
import check_three_cell_near_one_affine_seed_launch as previous

ten = previous.ten
revise_once = previous.revise_once
NOISE_EXPONENT = 530
MISMATCH_UPPER = F(201, 100)*ten(-164)
MISMATCH_ROOT = F(142, 100)*ten(-82)


def check_packing():
    """Replay DP1–DP3, including the direct squared Gaussian-clock bound."""
    source = getsource(packing.check_packing)
    source = revise_once(source, "580 <= n_min", "530 <= n_min")
    source = revise_once(source, "    assert 24**2 <= n_min+1\n", "")
    source = revise_once(
        source, "assert F(n_min+1,96) <= F(23,10)*n_min/200",
        "assert F(n_min+1,16) <= (F(23,10)*n_min/200)**2",
    )
    scope = vars(packing).copy()
    exec(compile(source, "<direct squared clock>", "exec"), scope)
    scope["check_packing"](NOISE_EXPONENT, 554)
    # (n+1)/n**2 decreases for n>=1. All later decades follow.
    e = ten(-NOISE_EXPONENT)
    packing_slack = MISMATCH_UPPER - ten(359)*e
    assert packing_slack > 0
    assert packing_slack**2 > 4*ten(202)*e
    assert MISMATCH_UPPER < MISMATCH_ROOT**2


def check_price_constants():
    """Recover prices from the bounded linear midpoint test and centroid rank."""
    e = ten(-NOISE_EXPONENT)
    gaussian_midpoint_variance = 1-e**2/4
    pi_lower = F(314,100)
    assert 2*pi_lower*gaussian_midpoint_variance > 6
    assert 60/gaussian_midpoint_variance < 61
    assert 1/gaussian_midpoint_variance < 2
    # Sum the three unsigned density differences before imposing the tail
    # bound, so the common multiplier costs at most 2/e per pair.
    assert 2*(60+gaussian_midpoint_variance/60)/gaussian_midpoint_variance < 122
    assert sum(F(7,3)**j/factorial(j) for j in range(9)) > 10
    assert 771*F(7,3) < 1800
    assert 2*40+2*176 == 432
    # Both centroid singular values before perturbing the translation map.
    assert (F(2,5)+ten(-3))**2*16*F(22,7) < 9
    assert 2*MISMATCH_UPPER < ten(-6)
    assert 80+792+F(60,100)+F(64,1000) < 873
    # Exact lattice overlap and a tighter bound on the smoothed perimeter.
    overlap = sum(isqrt(64-j*j)+1 for j in range(9))
    assert overlap == 58
    assert 4*F(3,5)*overlap*873 < 122000
    mesh = 5*ten(-166)
    smoothing_length = F(39,5)*ten(-29)*mesh
    omega = 100*25*smoothing_length+6000*e**2/smoothing_length**3
    assert F(9,8)/pi_lower < F(599,1000)**2
    assert omega < F(1,1000)
    assert 2300**2 > 320/packing.DENSITY
    assert 16*e < 2300*MISMATCH_ROOT


def coarse_binary_support(e):
    """Anchor a short cut by adjacent slope means in the longer collar."""
    R = ten(55)
    slope = ten(-3)
    half_cut = ten(4)
    parameter = 100*(4*R+1)
    support = ten(80)*parameter**4/slope**4
    upper = 3*ten(322)
    g = 9*ten(-10)
    assert e*upper < ten(-20)
    exp_step = F(9,4)
    exp_sum = sum(exp_step**j/factorial(j) for j in range(18))
    exp_tail = exp_step**18/(factorial(18)*(1-exp_step/19))
    assert exp_sum+exp_tail < 10  # exp(72) < 10^32.
    coefficient = 65536*F(22,7)*ten(32)/g**2
    coefficient *= 4*ten(7)+(2*ten(47)/g**2)*(e*upper)**3
    assert coefficient < ten(64)
    assert support < upper
    assert e < 1/upper
    assert e*ten(25)*101*(parameter+1)**2 < 1
    assert R > 4*previous.aa.BINARY_SCALE

    residual = ten(-526)
    tail = (R+1)*factorial(6)/(R**2/2)**6
    forcing = 2*(50*e+e**2*(R+R*slope+F(3,4))+tail)
    assert forcing < residual
    root = 3*ten(-31)
    assert F(4,5)*slope**2/R+8*residual*slope*R < root**2
    assert (1-(1+slope**2)/8)/(2*F(22,7)) > F(1,8)
    assert 1+slope**2 < F(101,100)**2
    assert 1/(2*F(22,7)) > F(39,100)**2
    assert F(101,100)*(residual/F(39,100)+(4+8*F(9,4))*root+4*slope*ten(-100)) < 50*root

    M = 3*half_cut
    assert 174**2 > M and 347**2 > 4*M+1
    height = (4*174+M*(8*347+50))*root
    area = 6*half_cut*height
    assert area < F(16, 10)*ten(-18)
    assert area < 18*ten(-27)*half_cut**2
    assert 2*slope < F(1,100)
    assert 1-6*slope-10*F(1,100) > F(1,2)
    assert F(1,10)-4*F(1,100) > F(1,20)
    return upper


def check_pin_given_d():
    """Replay the calibration, local fitting and pinning at the new launch."""
    source = getsource(previous.main)
    for old, new in (
        ("near_patch = ten(-81)", "near_patch = 2*ten(-71)"),
        ("far_patch = 3 * ten(-58)", "far_patch = 5*ten(-50)"),
        ("assert ten(-22) < 9 * ten(-13) * (2 * ten(-5))**2",
         "assert 2*ten(-17) < DP_DENSITY*(2*ten(-5))**2"),
        ('{"NEAR_PATCH": near_patch, "FAR_PATCH": far_patch}',
         '{"NEAR_PATCH": near_patch, "FAR_PATCH": far_patch, "COARSE_DENSITY": DP_DENSITY, "CHART_SCALE": ten(324)}'),
        ("e = ten(-650)", "e = ten(-NOISE_EXPONENT)"),
        ("mismatch = F(11, 10) * ten(-186)", "mismatch = MISMATCH_UPPER"),
        ("650, mismatch, 2 * ten(-93), far_patch, ten(8), 0",
         "NOISE_EXPONENT, mismatch, MISMATCH_ROOT, far_patch, ten(8), 0"),
        ('("R=F(401,100)*ten(469)", "R=F(401,100)*ten(411)"),',
         '("R=F(401,100)*ten(469)", "R=F(401,100)*ten(360)"),\n'
         '        ("(3*ten(133))**2*e<mismatch**2", "(2*ten(101))**2*e<mismatch**2"),'),
        ('ten(620)', 'ten(544)'),
        ('("ten(-23) / 256","ten(-22) / 256")',
         '("ten(-23) / 256","2*ten(-17) / 256"),\n'
         '        ("3 * ten(133)","2 * ten(101)"),\n'
         '        ("2 * ten(7) * root_mismatch","2300 * root_mismatch"),\n'
         '        ("320 / COARSE_DENSITY","320 * 16384"),\n'
         '        ("derivative_bound = 12000 + 402 + 3000 * 80**2","derivative_bound = 2"),\n'
         '        ("score_bound = 4 * ten(5)","score_bound = 61"),\n'
         '        ("assert 4 * 60 + 5 + 60 * 80**2 < score_bound","assert 60/(1-e**2/4)<score_bound"),\n'
         '        ("1100 * score_bound","432 * score_bound"),\n'
         '        ("819200 * ten(-266)","122 * ten(-181)"),\n'
         '        ("(F(3, 2) * ten(5) * variation / 2) * e","F(5,8)*variation*e")'),
        ('"fit_error = ten(-62)"', '"fit_error = F(39,5)**2*ten(-58)"'),
        ('"mesh = ten(-177)"', '"mesh = 5*ten(-166)"'),
        ('"mass_error_root_upper = ten(-29)"', '"mass_error_root_upper = ten(-26)"'),
        ('    coarse_start = coarse_start.replace("ten(-37)", "ten(-31)")',
         '    coarse_start = coarse_start.replace("ten(-37)", "(F(39,5)*ten(-29))")\n'
         '    coarse_start = revise_once(coarse_start,"10**6 * (radius + 1) * (F(39,5)*ten(-29))",'
         '"122000 * (F(39,5)*ten(-29))")'),
        ('check_sharp_packing=packing_check', 'check_sharp_packing=preverified_input'),
        ('CHART_SCALE=ten(405)', 'CHART_SCALE=ten(324), BINARY_XI=4*ten(-16), COARSE_DENSITY=DP_DENSITY'),
        ('ARM=ten(410)', 'ARM=ten(329)'),
        ('OBSERVATION_RADIUS=ten(411)', 'OBSERVATION_RADIUS=ten(330)'),
        ('("root_E_loc=ten(-300)", "root_E_loc=ten(-320)"),',
         '("root_E_loc=ten(-300)", "root_E_loc=ten(-290)"),'),
        ('na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(544)")',
         'na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(544)").replace('
         '"root_pin<target/2", "root_pin<ten(-8)*target")'),
        ('assert root_pin < ten(-27) * target', 'assert root_pin < ten(-8)*target'),
        ('assert total_annular < ten(-450) * target**2',
         'assert total_annular < ten(-240) * target**2\n'
         '    assert (target-root_pin)**2 > total_annular'),
        ('assert shell_height < ten(-295)', 'assert shell_height < ten(-160)'),
        ('Coarse SC1 graph support < 3e403, calibrated tie defect < 1e-18.',
         'Coarse SC1 graph support < 3e322, calibrated tie defect < 1.6e-18.'),
        ('Chart observation radius = 1e411 and launch radius = 4.01e411.',
         'Chart observation radius = 1e330 and launch radius = 4.01e360.'),
    ):
        source = revise_once(source, old, new)

    def preverified_input(e, n):
        assert n == NOISE_EXPONENT and e == ten(-NOISE_EXPONENT)

    scope = vars(previous).copy()
    scope.update(NOISE_EXPONENT=NOISE_EXPONENT, MISMATCH_UPPER=MISMATCH_UPPER,
                 MISMATCH_ROOT=MISMATCH_ROOT, coarse_binary_support=coarse_binary_support,
                 DP_DENSITY=packing.DENSITY,
                 preverified_input=preverified_input)
    exec(compile(source, "<translated pressure and anchored short seed>", "exec"), scope)
    scope["main"]()
    print("Pinning coefficient / fit tolerance < 1e-8.")
    print("Complete added noise range: 1e-554 < e <= 1e-530.")


def main():
    check_packing()
    check_price_constants()
    check_pin_given_d()


if __name__ == "__main__":
    main()
