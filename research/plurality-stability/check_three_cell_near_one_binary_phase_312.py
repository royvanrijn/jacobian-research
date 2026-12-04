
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
N=312
ENTRANCE_N=244
D_UPPER=F(24,10)*ten(-104)
D_ROOT=F(155,100)*ten(-52)
NEAR=2*ten(-41)
FAR=F(31,10)*ten(-26)
FAR_DENSITY=F(29,10)*ten(-44)
FAR_DEPTH=F(12,10)*ten(-30)
FAR_ALIGN=2*ten(-24)
LOOSE_DEPTH=ten(-20)
BINARY_DENSITY=F(7,5)
COUNT=F(16,10)*ten(107)
PRICE_RATE=3*ten(-48)
LAUNCH=F(401,100)*ten(175)
ARM=ten(174)
OBSERVATION=ten(175)
CENTER_MODEL=ten(165)
ALPHA=F(1,10)
XI=6*ten(-7)
XI_BINARY=ten(-6)
ALPHA_BINARY=F(129,1000)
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
        ("length = ten(-57)", "length = 8*ten(-50)"),
        ("assert ten(9)/length**2 == ten(123)", "assert ten(9)/length**2 < F(16,10)*ten(107)"),
        ("assert (12*ten(3))**90 < ten(N)", "assert (12*ten(3))**76 < ten(N)"),
        ("assert 1/F(2*(N+1))+1/F(8*19)<F(1,90)",
         "assert 1/F(2*(N+1))+1/F(8*17)<F(1,76)"),""")

    src=revise_once(src,"(1+ten(123)*D_UPPER)","(1+COUNT*D_UPPER)")
    src=revise_once(src,"assert 19**2 < N+1","assert 17**2 < N+1")
    src=revise_once(src,"assert 488<6*90","assert 368<6*76")
    src=revise_once(src,"far=ten(-44)*", "far=F(29,10)*ten(-44)*")
    src=revise_once(src,"ref.FAR/20000", "FAR_ALIGN")
    src=revise_once(src,"ref.NEAR/20000", "NEW_NEAR/20000")
    src=revise_once(src,"d < 4e-134 and sqrt(d) < 2.01e-67",
                        "d < 2.4e-104 and sqrt(d) < 1.55e-52")
    scope.update(FAR_ALIGN=FAR_ALIGN,NEW_NEAR=NEAR,COUNT=COUNT)
    exec(compile(src,"<unchanged second packing, new projection windows>", "exec"),scope)
    scope["check_packing"]()


def check_binary_fit():
    """A binary fit on B_20 using MQ3 in its unit observation disk."""
    aa=base.aa
    epsilon=XI_BINARY/16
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
    assert XI_BINARY < base.DENSITY*aa.BINARY_ALPHA**2
    assert aa.BINARY_ALPHA*aa.BINARY_SCALE >= 4
    return lam


def check_cut_geometry():
    cut, alpha = F(57,100), ALPHA_BINARY
    near_alpha=F(23,10)*ten(-5)
    far_depth=FAR_DEPTH/FAR
    H, rough = ten(4), ten(-3)
    # First extension is exactly concentric in the rough halfplane
    # frame. Points on the two added intervals have depth > H/2.
    assert H+H/2 <= 3*H and 6*rough < F(1,2)
    assert 2*rough < alpha and 10*H < base.aa.BINARY_SCALE
    # Same-center successive models: compare in the smaller B_2t.
    assert 2*(cut+alpha)+cut < 2
    assert cut-4*alpha>F(1,20)
    assert 2*3*(cut+alpha)<12
    # The long rough cut at the first fitting scale meets the same
    # bounds, since its reference half-length is at most that scale.
    assert 1+F(1,2)<2 and 1+cut+alpha<2
    assert min(F(1,2)-alpha,cut)-alpha>F(1,20)
    # Two equal scales at distinct far collar centers.
    shift=F(4096,10000)
    assert shift+cut+alpha+cut<2
    assert cut-alpha-2*4096*far_depth>F(1,20)
    assert 2*(shift+2*(cut+alpha)) < 12
    # Longer orientation join: R=2L/e, top binary cut scale t=FAR/(4096e).
    assert 2*(F(3,2)*FAR_ALIGN+2*(cut+alpha)*FAR/4096)<32*2*FAR_ALIGN
    assert (F(3,2)*FAR_ALIGN+(2*cut+alpha)*FAR/4096)<2*FAR_ALIGN
    assert 17*(16*FAR_ALIGN+ten(-N))<ten(-14)
    assert 2*FAR_ALIGN/(FAR/4096)<ten(6)
    assert FAR_DENSITY*base.DENSITY*LOOSE_DEPTH**2>D_UPPER
    assert FAR_DENSITY*BINARY_DENSITY*FAR_DEPTH**2>D_UPPER
    # Application of (WT1) with observation radius d_f and t=d_f/(4e).
    assert FAR_DEPTH/(4*ten(-N)) > base.aa.BINARY_SCALE
    assert FAR_DEPTH < (4*FAR/4096)
    assert 20*FAR_DEPTH+4*LOOSE_DEPTH < ten(-3)/4
    # Model offset ≤α_b times d_f/4, area mismatch ≤ξ_b d_f²/16.
    assert F(157,100)-ALPHA_BINARY/2-XI_BINARY/16 > BINARY_DENSITY
    # Binary-to-centered-tripod join and unchanged ternary join.
    assert (cut-alpha)/1024-2*near_alpha > F(1,25000)
    assert F(1,10240)-(2+F(1,1024))*near_alpha>F(1,20000)
    assert 16*F(1,1024)<F(1,16)
    assert 2*(1+(cut+alpha)/1024+1+F(1,10)+2*near_alpha) < 12
    # Binary-to-launch-tripod join in the same reference B_8R.
    assert (cut-alpha)/10000-2*ten(-20)>F(1,2*100000)
    assert 16*F(1,10000)<F(1,100)
    assert 2*(5+(cut+alpha)/10000+1+F(1,10)+2*ten(-20)) < 14
    assert 5+(cut+alpha)/10000+cut/10000 < 8
    scale_physical=max(ten(-N)*LAUNCH/10000,FAR/4096,NEAR/1024)
    assert 16*alpha*scale_physical*102 < ten(-23)


def check_composed():
    ctx.prec=128
    radius=arb("14.028")
    assert (-radius*radius/2).exp()/(2*arb.pi())>arb("2.9e-44")
    assert arb.pi()>arb("3.14")
    src=getsource(base.check_pinning)
    for old,new in (
        ("(ten(54))**2 * e <= mismatch**2",
         "F(144,100)*ten(101)*e*(1+F(16,10)*ten(107)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ("(ten(54))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),
        ("(ten(54))**2*e<mismatch**2",
         "F(144,100)*ten(101)*e*(1+F(16,10)*ten(107)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ('("ten(-128)", "ten(-44)")','("ten(-128)", "F(29,10)*ten(-44)")'),
        ('4 * e * upper_binary_scale * 40**2 * (1 + 67 * 16)',
         '4 * e * upper_binary_scale * 20**2 * (1 + 67 * 16)'),
        ('"2 * e * LAUNCH_RADIUS <= ten(-144)"',
         '"2 * e * LAUNCH_RADIUS < ten(-20)"'),
        ("root_E_loc=ten(-210)","root_E_loc=ten(-170)"),
        ("return root_pin,target,2*A,H","return root_pin,target,2*A,H,price,pivot"),
        ("root_pin, target, total_annular, shell_height = scope",
         "root_pin, target, total_annular, shell_height, price, pivot = scope"),
        ("aa, check_patches=patch_check, check_local_chart=local_chart_check,",
         "aa, check_patches=patch_check, check_local_chart=local_chart_check, check_binary_fit=check_binary_fit,"),
        ("16 * NEAR_PATCH * ten(-17)","16 * NEAR_PATCH * ten(-24)"),
        ("    assert root_pin < F(2,1000)*target",
         """    assert root_pin < ten(-38)*target
    assert price < 3*ten(-48)*e and pivot < 4*ten(-49)
    assert root_pin < F(2,1000)*target"""),
        ('total_annular < ten(-220)*target**2','total_annular < ten(-180)*target**2'),
        ("shell_height < ten(-185)", "shell_height < ten(-130)"),
        ('Complete added noise range: 1e-389 < e <= 1e-375.',
         'Complete added noise range: 1e-368 < e <= 1e-312.'),
    ):
        src=revise_once(src,old,new)

    # Shrink launch, observation and centered ternary scales together.
    src=revise_once(src,'("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(210)")',
                       '("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(175)")')
    src=revise_once(src,'("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)")',
        '''("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)"),
        ("ten(44) < (16 * ten(203))**2", "ten(44) < (16 * ten(165))**2")''')
    assert src.count("ten(209)")==2 and src.count("ten(210)")==2
    src=src.replace("ten(209)","ten(174)").replace('"OBSERVATION_RADIUS": ten(210)','"OBSERVATION_RADIUS": ten(175)').replace("OBSERVATION_RADIUS=ten(210)","OBSERVATION_RADIUS=ten(175)")
    src=revise_once(src,'na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(319)")',
                        'na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(266)")')

    # New cut depth, with the same pure join and stress bounds.
    orig=f"""("alpha = ten(-5)", "alpha = F(23,10)*ten(-5)"),"""
    repl=orig+"""
         ("depth = 4 * ten(-6) * patch", "depth = F(12,10)*ten(-30) if patch==FAR_PATCH else 4*ten(-6)*patch"),
         ("test_radius = patch / 20000", "test_radius = 2*ten(-24) if patch==FAR_PATCH else patch/20000"),
         ("mismatch < density_floor * COARSE_DENSITY * depth**2",
          "mismatch < density_floor*(F(7,5) if patch==FAR_PATCH else COARSE_DENSITY)*depth**2"),
         ("sqrt_two_upper() * test_radius < patch / ten(4)",
          "sqrt_two_upper()*test_radius < (ten(-3) if patch==FAR_PATCH else patch/4)"),
         ("F(1, 10) - BINARY_ALPHA - 2 * 4096 * depth / patch",
          "F(57, 100) - BINARY_ALPHA - 2 * 4096 * depth / patch"),
         ("F(1, 10) - 4 * BINARY_ALPHA", "F(57, 100) - 4 * BINARY_ALPHA"),
         ("(F(1, 10) - BINARY_ALPHA) / 10**4",
          "(F(57, 100) - BINARY_ALPHA) / 10**4"),
         ("F(1, 10) + 2 * (F(1, 10) + BINARY_ALPHA)",
          "F(57, 100) + 2 * (F(57, 100) + BINARY_ALPHA)"),"""
    chart_source_marker='[("16 * 20000**2", "16 * 25000**2")]'
    seed_replacement='("1800 * CHART_SEED * BINARY_CUT**2", "160*ten(-18)")'
    near_scale_replacement=repr(("ARM / 1024 > ten(203)", "ARM / 1024 > ten(165)"))
    long_force_replacement=repr(("6 * (4 * seed_error + 2 * short_calibration + force_error)",
        "6*(4*seed_error+2*short_calibration+force_error+2*ten(6)*(16*(4*ten(-24)+16*ten(-48)*ten(-20))+4*ten(-24)*ten(-20)+ten(6)*long_tail))"))
    src=revise_once(src,chart_source_marker,
          '[("16 * 20000**2", "16 * 25000**2"), '+seed_replacement+', '+long_force_replacement+', '+near_scale_replacement+']')
    src=revise_once(src,orig,repl)
    src=revise_once(src,
        '"(F(1, 10) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 25000)"',
        '"(F(57, 100) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 25000)"')
    src=revise_once(src,"BINARY_XI=XI_BINARY, COARSE_DENSITY=DENSITY,",
        "BINARY_XI=XI_BINARY, BINARY_ALPHA=ALPHA_BINARY, COARSE_DENSITY=DENSITY,")

    phase=revise_once(getsource(base.check_phase_parameters),
                      'assert 2*e*R_LAUNCH < ten(-55)*XI_LAUNCH**2',
                      'assert 16*e*R_LAUNCH*alpha*106 < ten(-23)')
    for old,new in (("assert XI_BINARY < DENSITY/100**2",
                     "assert XI_BINARY < DENSITY*ALPHA_BINARY**2"),
                    ("(F(1,10)-F(1,100))/1024",
                     "(F(57,100)-ALPHA_BINARY)/1024")):
        phase=revise_once(phase,old,new)
    phase=revise_once(phase,
        "assert (16*e*R_LAUNCH)*(1+67*101)*2053**2 < lam_launch",
        '''length_launch=16*e*R_LAUNCH
    center_launch=2300*D_ROOT
    h_launch=2053*length_launch
    assert (center_launch+h_launch)*h_launch < F(1,100) and 3*h_launch<ten(-12)
    factor_launch=6*F(22,7)*3*ten(-48)+F(3,2)*ten(23)*F(22,7)**2*h_launch**2
    factor_launch+=67*(center_launch+h_launch+e)
    assert factor_launch<ten(-24)
    assert length_launch*2053**2*ten(-24)<lam_launch''')
    for old,new in (("factor=6*F(22,7)*ten(-20)","factor=6*F(22,7)*3*ten(-48)"),
                    ("assert factor < ten(-17)","assert factor < ten(-24)"),
                    ("assert length*2053**2*ten(-17)","assert length*2053**2*ten(-24)")):
        phase=revise_once(phase,old,new)
    phase=revise_once(phase,"ALPHA_NEAR*ten(203)>4","ALPHA_NEAR*ten(165)>4")
    coarse=revise_once(getsource(base.coarse_binary_support),
                       'residual = ten(-371)','residual = ten(-308)')
    scope=vars(base).copy()
    scope.update(N=N,D_UPPER=D_UPPER,D_ROOT=D_ROOT,NEAR=NEAR,FAR=FAR,
                 check_binary_fit=check_binary_fit,XI_BINARY=XI_BINARY,ALPHA_BINARY=ALPHA_BINARY,R_LAUNCH=LAUNCH)
    exec(compile(phase,"<direct launch tests, phase density guard>","exec"),scope)
    exec(compile(coarse,"<AF5 residual at the new noise>","exec"),scope)
    exec(compile(src,"<updated physical patches and composed comparison>","exec"),scope)
    scope["check_pinning"]()
    from check_three_cell_weighted_exterior_seed import check as check_exterior_seed
    assert D_UPPER < ten(-85)
    check_exterior_seed()



def main():
    check_first_packing()
    check_second_packing()
    check_cut_geometry()
    check_composed()


if __name__=="__main__":
    main()
