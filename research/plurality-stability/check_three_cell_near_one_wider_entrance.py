
#!/usr/bin/env python3
"""Replay the wider unpriced entrance and localized binary trace chart."""
from fractions import Fraction as F
from inspect import getsource

from flint import arb, ctx

import check_three_cell_near_one_clock_rebudget as clocks
import check_three_cell_near_one_coarse_bypass as bypass

base=clocks.ref
ten=base.ten
revise_once=base.revise_once
N=350
ENTRANCE_N=244
D_UPPER=F(405,100)*ten(-125)
D_ROOT=F(64,10)*ten(-63)
NEAR=6*ten(-52)
FAR=F(105,100)*ten(-30)
FAR_DENSITY=F(29,10)*ten(-44)
ALPHA=F(1,10)
XI=6*ten(-7)
PACK_SCALE=9*ten(45)
ENTRANCE_LENGTH=5*ten(-59)


def check_first_packing():
    """Unpriced Gaussian transfer into the integrated-seam MQ1-MQ3 fit."""
    bypass.check_unpriced_density()
    src=getsource(bypass.check_model_fit)
    for old,new in (
       ("(xi/256)**2/(2*ten(20))","(xi/256)**2/(2*ten(13))"),
       ("seam = model_tolerance**2/ten(8)",
        "seam = F(4,25)*model_tolerance*(xi/256)/700000"),
       ("assert (48**2)*K*seam < model_tolerance**2",
        "assert 6*(1+seam)*seam/((xi/256)/700000)<model_tolerance"),
       ("assert model_tolerance < ten(-40)","assert model_tolerance < ten(-30)"),
       ("factorial(100)/(delta*exponent**100)","factorial(200)/(delta*exponent**200)"),
    ):
        src=revise_once(src,old,new)
    scope=vars(bypass).copy()
    scope.update(ALPHA=ALPHA)
    exec(compile(src,"<unpriced integrated seam>", "exec"),scope)
    scope["check_model_fit"](ENTRANCE_N,368,XI,PACK_SCALE,ENTRANCE_LENGTH,7*ten(19),ten(-23))

    # Unpriced phase density and the first, unweighted square repair.
    e=ten(-ENTRANCE_N)
    assert 4*PACK_SCALE**2*(1+ten(9)/ENTRANCE_LENGTH**2)<F(13,10)*ten(218)
    expected=F(53,10)*ten(219)
    assert 40*F(13,10)*ten(218)+10+40+8<expected
    assert 60*e<F(1,2) and 2*(expected+60)<F(11,10)*ten(220)
    assert 34**2*10<108**2
    assert ENTRANCE_N % 2 == 0
    perimeter_error=F(11,10)*ten(220)*e+108*ten(-(ENTRANCE_N//2))
    assert 20*e<ten(-8)
    assert ten(7)*perimeter_error<(ten(-8)-20*e)**2
    print("Unpriced integrated seam gives first alignment at e <= 10^-244.")


def check_second_packing():
    scope=vars(clocks).copy()
    scope.update(N=N,D_UPPER=D_UPPER,D_ROOT=D_ROOT)
    # The old chart-area ceilings in this helper are replaced by the
    # directly checked updated physical patch test in check_composed.
    src=getsource(clocks.check_packing)
    src=revise_once(src,'        ("< 2*ten(98)", "< MEAN_COEFFICIENT"),',
         """        ("< 2*ten(98)", "< MEAN_COEFFICIENT"),
        ("assert (12*ten(3))**90 < ten(N)", "assert (12*ten(3))**85 < ten(N)"),
        ("assert 1/F(2*(N+1))+1/F(8*19)<F(1,90)",
         "assert 1/F(2*(N+1))+1/F(8*18)<F(1,85)"),""")

    src=revise_once(src,"assert 19**2 < N+1","assert 18**2 < N+1")
    src=revise_once(src,"assert 488<6*90","assert 488<6*85")
    src=revise_once(src,"far=ten(-44)*", "far=F(29,10)*ten(-44)*")
    src=revise_once(src,"ref.FAR/20000", "NEW_FAR/20000")
    src=revise_once(src,"ref.NEAR/20000", "NEW_NEAR/20000")
    src=revise_once(src,"d < 4e-134 and sqrt(d) < 2.01e-67",
                        "d < 4.05e-125 and sqrt(d) < 6.4e-63")
    scope.update(NEW_FAR=FAR,NEW_NEAR=NEAR)
    exec(compile(src,"<unchanged second packing, new projection windows>", "exec"),scope)
    scope["check_packing"]()


def check_binary_fit():
    """A binary fit on B_20 using MQ3 in its unit observation disk."""
    aa=base.aa
    epsilon=base.XI_BINARY/16
    lam=epsilon**2/(3*ten(8))
    w=lam/1000
    delta=1/(4*aa.BINARY_SCALE)
    assert epsilon <= F(1,100)
    assert delta <= ten(-6)*lam
    tail=ten(5)*aa.positive_exp_tail(w**2/(2*delta**2))/delta
    assert tail < lam/10
    pi_upper=F(22,7)
    assert pi_upper*17+2*lam<54 and pi_upper*18+2*lam<57
    assert F(12,5)*(F(4,5)*pi_upper*18+2*lam)<160
    assert (54+(16080*delta+114*w)/lam)/14<F(39,10)
    assert 4*(1-F(2,100))>F(39,10)
    assert 4*F(39,10)*lam+300*w<16*lam
    assert 4*100*lam*30800*20<epsilon**2
    assert base.XI_BINARY < base.DENSITY*aa.BINARY_ALPHA**2
    assert aa.BINARY_ALPHA*aa.BINARY_SCALE >= 4
    return lam


def check_composed():
    ctx.prec=128
    radius=arb("14.028")
    assert (-radius*radius/2).exp()/(2*arb.pi())>arb("2.9e-44")
    src=getsource(base.check_pinning)
    for old,new in (
        ("(ten(54))**2 * e <= mismatch**2",
         "F(144,100)*ten(101)*e*(1+ten(123)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ("(ten(54))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),
        ("(ten(54))**2*e<mismatch**2",
         "F(144,100)*ten(101)*e*(1+ten(123)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ('("ten(-128)", "ten(-44)")','("ten(-128)", "F(29,10)*ten(-44)")'),
        ('4 * e * upper_binary_scale * 40**2 * (1 + 67 * 16)',
         '4 * e * upper_binary_scale * 20**2 * (1 + 67 * 16)'),
        ('"2 * e * LAUNCH_RADIUS <= ten(-144)"',
         '"2 * e * LAUNCH_RADIUS < ten(-20)"'),
        ("root_E_loc=ten(-210)","root_E_loc=ten(-200)"),
        ("return root_pin,target,2*A,H","return root_pin,target,2*A,H,price,pivot"),
        ("root_pin, target, total_annular, shell_height = scope",
         "root_pin, target, total_annular, shell_height, price, pivot = scope"),
        ("aa, check_patches=patch_check, check_local_chart=local_chart_check,",
         "aa, check_patches=patch_check, check_local_chart=local_chart_check, check_binary_fit=check_binary_fit,"),
        ("    assert root_pin < F(2,1000)*target",
         """    assert root_pin < 3*ten(-36)*target
    assert price < 2*ten(-58)*e and pivot < 2*ten(-59)
    assert root_pin < F(2,1000)*target"""),
        ('total_annular < ten(-220)*target**2','total_annular < ten(-230)*target**2'),
        ("shell_height < ten(-185)", "shell_height < ten(-170)"),
        ('Complete added noise range: 1e-389 < e <= 1e-375.',
         'Complete added noise range: 1e-368 < e <= 1e-350.'),
    ):
        src=revise_once(src,old,new)

    phase=revise_once(getsource(base.check_phase_parameters),
                      'assert 2*e*R_LAUNCH < ten(-55)*XI_LAUNCH**2',
                      'assert 16*e*R_LAUNCH*alpha*106 < ten(-23)')
    coarse=revise_once(getsource(base.coarse_binary_support),
                       'residual = ten(-371)','residual = ten(-346)')
    scope=vars(base).copy()
    scope.update(N=N,D_UPPER=D_UPPER,D_ROOT=D_ROOT,NEAR=NEAR,FAR=FAR,
                 check_binary_fit=check_binary_fit)
    exec(compile(phase,"<direct launch tests, phase density guard>","exec"),scope)
    exec(compile(coarse,"<AF5 residual at the new noise>","exec"),scope)
    exec(compile(src,"<updated physical patches and composed comparison>","exec"),scope)
    scope["check_pinning"]()


def main():
    check_first_packing()
    check_second_packing()
    check_composed()


if __name__=="__main__":
    main()
