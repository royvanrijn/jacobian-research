#!/usr/bin/env python3
"""Replay the short launch and coarea packed-weight estimate through e=1e-172."""
from fractions import Fraction as F
from inspect import getsource
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_near_one_clock_rebudget as clocks
import check_three_cell_near_one_coarse_bypass as bypass

base=clocks.ref
ten=base.ten
revise_once=base.revise_once
N=172
D_UPPER=3*ten(-60)
D_ROUGH=7*ten(-30)
D_ROOT=F(18,10)*ten(-30)
NEAR=9*ten(-26)
FAR=F(318,100)*ten(-26)
FAR_DENSITY=F(29,10)*ten(-44)
FAR_DEPTH=F(151,100)*ten(-30)
FAR_ALIGN=5*ten(-24)
LOOSE_DEPTH=8*ten(-10)
WIDE_OBSERVATION=6*ten(-17)
PACK_LENGTH=F(35,10)*ten(-44)
COUNT=900/PACK_LENGTH**2
PRICE_RATE=4*ten(-39)
PRICE_GAIN=2*ten(56)
PIVOT_MAX=F(83,10)*ten(-58)
LAUNCH=3*ten(115)
ARM=F(55,10)*ten(113)
OBSERVATION=5*ten(114)
CENTER_MODEL=ten(98)
CHART_SCALE=F(17,10)*ten(111)
BINARY_SCALE=ten(32)
BINARY_CUT=F(65)
XI_LAUNCH=3*ten(-29)
LAUNCH_SLOPE=F(99,10)*ten(-11)
ALPHA_LAUNCH=F(22,10)*ten(-13)
E_B_RATE=ten(48)
TILT_RATE=8401*E_B_RATE
DELTA_RATE=5*ten(13)
ALPHA=F(249,2000)
XI=F(94,10)*ten(-7)
XI_BINARY=ten(-6)
ALPHA_BINARY=F(129,1000)
PACK_SCALE=F(24,10)*ten(45)


def check_first_packing():
    from check_three_cell_large_window_phase_density import main as check_density_window
    from check_three_cell_unpriced_gradient_clock_172 import check_first_packing
    check_density_window()
    check_first_packing()

def check_integrated_seam(scope):
    seam = getsource(base.check_seam)
    seam = revise_once(seam, "u = epsilon/ten(6)", "u = epsilon/700000")
    seam = revise_once(seam, "w = lam*u/100", "w = F(4,25)*lam*u")
    seam = revise_once(seam, "48*w/u < lam", "6*(1+w)*w/u < lam")
    exec(compile(seam, "<integrated angular seam>", "exec"), scope)
    return scope["check_seam"]


def check_second_packing():
    """Model, weighted disk count, local cut, rounding and orbit bound."""
    n_low, n_high = N, 367
    e = ten(-n_low)
    length = PACK_LENGTH
    model = getsource(bypass.check_model_fit)
    for old,new in (
       ("(xi/256)**2/(2*ten(20))","(xi/256)**2/(2*ten(13))"),
       ("seam = model_tolerance**2/ten(8)",
        "seam = F(4,25)*model_tolerance*(xi/256)/700000"),
       ("assert (48**2)*K*seam < model_tolerance**2",
        "assert 6*(1+seam)*seam/((xi/256)/700000)<model_tolerance"),
       ("assert model_tolerance < ten(-40)","assert model_tolerance < ten(-30)"),
       ("factorial(100)/(delta*exponent**100)","factorial(200)/(delta*exponent**200)"),
    ):
        model=revise_once(model,old,new)
    scope=vars(bypass).copy()
    scope.update(ALPHA=ALPHA)
    exec(compile(model,"<direct weighted-packing model transfer>", "exec"),scope)
    # Direct translation first variation after the unpriced coarse entrance.
    assert F(42,100)**2*16*F(22,7)<9
    assert F(42,100)-2*ten(-4)>F(2,5)
    assert 101*ten(368)<2**5000
    assert F(202)/(2*F(2,5))<300
    # MF8 weighted price and cubic repair, divided by K^2 times length.
    assert F(15,10)*ten(23)*F(22,7)**2*bypass.K**2*(16*length)**2<F(1,100)
    assert 4 * F(1415,1000) * 300 * F(22,7) + F(1,100) < 6000
    scope["check_model_fit"](n_low,n_high,XI,PACK_SCALE,length,6000,ten(-14))
    check_integrated_seam(vars(base).copy())(XI)

    # A model centered at a far selected score center charges a full
    # sector inside a disk B_t that is disjoint from all other tests.
    t=length/16
    a=e*PACK_SCALE
    witness=4*(n_high+1)*e
    assert a<t and witness<t/200 and 2*(ALPHA+witness/t)<F(1,4)
    assert 2*t<=length/8 and 2*t<length
    assert F(314,100)/3*F(3,4)**2-XI > F(58,100)
    assert 2*16**2/F(58,100)<900
    assert 900/length**2==COUNT

    # (SL4) plus the one-label fill controls the actual disagreement
    # with a first endpoint in B_(a/e), also for three labels.
    M=10*(n_high+1)
    assert e*(M+2)<ten(-33) and a*(M+2)<ten(-14)
    assert length*(M+1)<F(1,100) and base.exp_upper(F(1,100),12)<2
    assert F(6)*F(256,100)*ten(9)*F(22,7)*a + F(15,10)*ten(23)*F(22,7)**2*a**3<F(1,100)
    assert 8*F(6,5)*3*2*F(102,100)*6<360
    mean=9*ten(47)
    assert 360*PACK_SCALE+10+40+8+200*5<mean
    assert mean*e*(1+COUNT*ten(-8))<F(1,2)

    # Clock, translation and orbit inputs.
    assert 16*(n_high+1)<77**2
    assert base.exp_upper(F(77,16),40)<130 and 2*78*130+1<3*ten(6)
    assert base.exp_upper(F(1),20)<10
    assert F(160,3)*ten(-(n_low+1))<1
    assert F(1,100)+F(1,100)+F(10,11)<1
    assert 500*e<F(1,200) and ten(-8)<F(1,200)
    assert 10*500*e<F(1,16)
    assert F(11,10)*mean+10*500*300*ten(6)<E_B_RATE
    assert 500+32*10*500*300*ten(6)<5*ten(13)
    rough_slack=D_ROUGH-DELTA_RATE*e
    assert rough_slack>0 and rough_slack**2>4*F(12,5)*8400*E_B_RATE*e*(1+COUNT*D_ROUGH)
    rough_perimeter=E_B_RATE*e*(1+COUNT*D_ROUGH)
    rough_tilt=8401*rough_perimeter
    cap=2*ten(-26)
    assert F(13,100)/128>F(1,1000)
    assert (cap/2000)**2>4*F(12,5)*8400*rough_perimeter
    # Fixed rough clock fit on B_(9s/8), s in [length,2*cap].
    # Each winner witness is within length/200 of its center.
    assert 2*cap*4<ten(-23) and 4*e<ALPHA*length
    assert 1+witness/length+ALPHA<F(9,8)
    assert 8*ALPHA<1 and witness<ALPHA*length
    assert rough_tilt/(F(13,100)*F(9,8)*length)<1
    rounding=DELTA_RATE*e/(F(13,100)*length**2)
    assert XI>rounding
    rough_width=F(9,8)*length
    assert witness+rough_width/16<rough_width/8
    assert 4*e<rough_width/16
    assert 17*F(9,8)*2*cap/16 < ten(-14)
    phase_mass=F(1,400*256)-DELTA_RATE*e/(F(13,100)*rough_width**2)
    assert phase_mass>0 and phase_mass**2>12*rough_tilt/(F(13,100)*rough_width)
    assert (10*arb(3).sqrt()+2*arb(10).sqrt())<24
    assert (XI-rounding)**2>F(9,8)**3*24**2*rough_tilt/(F(13,100)*length)
    assert XI<ALPHA**2/16384
    # At most one center has radius ≤ cap. Each other center
    # has the same local wrong-label witness as before, but its
    # fixed comparison prism now has width cap/32.
    assert F(86,100)**2<F(3,4)
    assert F(86,100)*cap-t>cap/16
    inv_coefficient=2000*TILT_RATE*e/(cap*F(58,200)*t**2)
    inv_additive=DELTA_RATE*e/(F(58,200)*t**2)
    assert inv_coefficient<F(1,10) and inv_additive<ten(-67)
    assert F(1,4)+inv_coefficient+inv_additive < 1-inv_coefficient
    # Re-round using refined packed-weight sum ≤1. Include two
    # local Markov budgets with the three inherited clock shares.
    assert F(1,100)+F(1,100)+F(10,11)+2*F(1,32)<1
    assert 2*(32*600*2+5000*32*6144*2)<4*ten(9)
    slack=D_UPPER-DELTA_RATE*e
    assert slack>0 and slack**2>4*F(12,5)*8400*E_B_RATE*e
    assert D_UPPER < D_ROOT**2
    print("Intrinsic packed-weight bound gives d < 3e-60 and sqrt(d) < 1.8e-30.")


def check_pressure_and_pivot():
    e=ten(-N)
    # Price from common-clock perimeter calibration and the
    # midpoint identity normalized by e. Tails are uniform to n=368.
    assert F(13,10)*F(13,10)*ten(56)<PRICE_GAIN
    assert (60*F(227,100)*ten(50)+
        2*60*8400*E_B_RATE+F(3601)*6*ten(13)+
        60*(F(113,100)*ten(50)+60*6*ten(13))+1000)< F(13,10)*ten(56)
    assert 1800*F(3,7)>771 and F(122)*ten(-771+2*368)<1
    # Nested tripod pivot. All models are taken from the same
    # balanced B, hence share exactly its centroid orientation.
    sqrt_e_cap=ten(-86)
    assert e <= sqrt_e_cap**2 and PIVOT_MAX==F(83,10)*ten(28)*sqrt_e_cap
    # Gaussian score-regret slicing implies the stronger d gauge.
    cap=F(33,10)*ten(27)
    assert cap>DELTA_RATE*sqrt_e_cap
    assert (cap-DELTA_RATE*sqrt_e_cap)**2 > 4*F(12,5)*8400*E_B_RATE
    # Use DP2 in B_{R/16} for R<=4e-23. For R>=1e-23 that
    # ball contains B_{R/32}(0), supplying all three old phases.
    near_center=8*ten(-6)*NEAR
    assert near_center<ten(-23)/32 and near_center<F(1,80)
    assert 3*(4*ten(-23))/16<ten(-23)
    assert ten(34)>4096*e
    assert ten(17)*sqrt_e_cap<F(1,800)
    r_min_tilt=TILT_RATE*sqrt_e_cap/(F(13,100)*ten(17))
    r_min_error=DELTA_RATE/(F(13,100)*ten(34))
    phase_floor=1/F(16384*256)
    fit_cap=4*ten(-20)
    assert phase_floor>fit_cap>r_min_error
    assert (fit_cap-r_min_error)**2>64**2*r_min_tilt
    assert D_UPPER/(F(13,100)*ten(-46))+phase_floor < F(1,1024)
    # Same-frame strips are in B_{R/2} and exclude spectators.
    assert F(86,100)**2<F(3,4) and F(86,100)*F(1,4)>F(1,16)+F(1,8)
    assert F(3,8)**2+F(1,8)**2<F(1,2)**2 and 12**2>2*8**2
    # Use the whole pair slab with a linear regret at the initial
    # scale R0: its tangential width is R0/8, and at least
    # R0*delta/8 minus D_B of its area retains the wrong label.
    # Integrating the least possible normal depth gives
    # L >= (phi*R0/16) (delta-8*D_B/R0)_+^2.
    r0=F(1,800)
    assert near_center<r0/8
    tilt_scale=12*64*(1+(1+F(354,1000))/(1-F(708,1000)))
    assert F(708,1000)**2>F(1,2) and F(354,1000)**2>F(1,8)
    assert tilt_scale**2*r0*TILT_RATE/F(13,100) < (4*ten(28))**2
    assert 32*8400*E_B_RATE/(F(13,100)*r0) < (F(42,10)*ten(28))**2
    shift_cap=F(82,10)*ten(28)+24*DELTA_RATE/(F(13,100)*ten(17))
    shift_cap+=F(25,10)*ten(16)
    assert shift_cap<F(83,10)*ten(28)


def check_binary_fit():
    """A binary fit on B_20 using MQ3 in its unit observation disk."""
    aa=base.aa
    epsilon=XI_BINARY/16
    lam=epsilon**2/(25*ten(7))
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


def phase_depth(e,depth,density_floor,coarse_density):
    # Euclidean depth from a reference sector yields one supporting
    # score gap at least depth/2. Keep half that gap on the witness disk.
    radius=min(depth/4,ten(-17))
    assert 4*e<radius and 17*radius<ten(-14) and 17*e<ten(-33)
    retained=density_floor*coarse_density*radius**2-DELTA_RATE*e
    assert retained>0
    assert retained*depth/4 > 8400*E_B_RATE*e
    return True


def check_cut_geometry():
    cut, alpha = F(57,100), ALPHA_BINARY
    near_alpha=F(23,10)*ten(-5)
    far_depth=FAR_DEPTH/FAR
    H, rough = BINARY_CUT, ten(-3)
    # First extension is exactly concentric in the rough halfplane
    # frame. Points on the two added intervals have depth > H/2.
    assert H+H/2 <= 3*H and 6*rough < F(1,2)
    assert 2*rough < alpha and 10*H < BINARY_SCALE
    # Short dyadic ratio ≤1/2. Their joint tail, including an
    # initial jump of up to 10H, is bounded by 100 H times
    # the exponential at H/2 depth before the force multiplier.
    assert 2*base.aa.positive_exp_tail(3*H**2/64,6)<F(1,2)
    assert 10+4*10*base.aa.positive_exp_tail(99*H**2/64,6)<100
    assert 3*(BINARY_SCALE+H)<2*ten(40)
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
    assert 2*FAR_ALIGN/(FAR/4096)<2*ten(6)
    assert phase_depth(ten(-N),LOOSE_DEPTH,FAR_DENSITY,base.DENSITY)
    # Far binary inversion from the wide disk. A retained wrong-phase
    # strip contributes its reference score loss to the same clock.
    e=ten(-N)
    assert 20*WIDE_OBSERVATION+4*LOOSE_DEPTH < ten(-3)/4
    assert F(14027,1000)+WIDE_OBSERVATION<F(14028,1000)
    assert D_UPPER+DELTA_RATE*e<FAR_DEPTH/10000
    assert F(13,100)/16-F(1,10000)>F(1,300)
    # The binary TI3 comparator from the fixed centroid clock
    # uses the exact reference normal. DP2 puts its line within
    # d_f/100 of the tie by testing both winning phases.
    r=FAR_DEPTH/5
    assert 4*e<r and r*17<ten(-23) and r<WIDE_OBSERVATION
    assert 16000*e<r
    fit_error=r**2/8
    drift=DELTA_RATE*e/FAR_DENSITY
    assert fit_error>drift
    assert (fit_error-drift)**2>4*TILT_RATE*e*WIDE_OBSERVATION**3/FAR_DENSITY
    chord=F(99,100)*WIDE_OBSERVATION
    assert chord**2 < WIDE_OBSERVATION**2-FAR_DEPTH**2/4
    wrong_area=2*chord*(FAR_DEPTH/2-r)-fit_error
    assert wrong_area>F(59,100)*WIDE_OBSERVATION*FAR_DEPTH
    x_mass=FAR_DENSITY*wrong_area-DELTA_RATE*e
    assert x_mass>0 and x_mass*FAR_DEPTH/2 > 8400*E_B_RATE*e
    # Binary-to-centered-tripod join and unchanged ternary join.
    assert (cut-alpha)/1024-2*near_alpha > F(1,25000)
    assert F(1,10240)-(2+F(1,1024))*near_alpha>F(1,20000)
    assert 16*F(1,1024)<F(1,16)
    assert 2*(1+(cut+alpha)/1024+1+F(1,10)+2*near_alpha) < 12
    # Binary-to-launch-tripod join in the same reference B_8R.
    assert (cut-alpha)/10000-2*ALPHA_LAUNCH>F(1,2*100000)
    assert 16*F(1,10000)<F(1,100)
    assert 2*(5+(cut+alpha)/10000+1+F(1,10)+2*ALPHA_LAUNCH) < 14
    assert 5+(cut+alpha)/10000+cut/10000 < 8
    scale_physical=max(ten(-N)*LAUNCH/10000,FAR/4096,NEAR/1024)
    assert 16*alpha*scale_physical*102 < ten(-23)


def tilt_fit_guard(e,scale,xi):
    # The coarea fit on B_(3w) to B_w is used at w=16 e scale.
    # A local-clock selection has unweighted transfer ≤4e9 e w.
    width=16*e*scale
    ratio=TILT_RATE/(F(13,100)*16*scale)
    assert width*6+5*ten(-44)<F(1,100)
    assert 6*width*17<ten(-14)
    assert 5000*e < width
    assert ratio < 1 and 6*F(22,7)/F(17,10)+ratio < 12
    local_transfer=4*ten(9)/(16*scale)
    assert local_transfer<xi/256
    assert (xi/256-local_transfer)**2>64**2*ratio
    return True


def triple_launch_fit_guard(e,scale,xi):
    radius_multiplier=9
    width=radius_multiplier*e*scale
    ratio=TILT_RATE/(F(13,100)*radius_multiplier*scale)
    local_transfer=4*ten(9)/(radius_multiplier*scale)
    assert width*6+5*ten(-44)<F(1,100) and width*6*17<ten(-14)
    assert 4000*e<width and 17*e<ten(-33)
    assert 17*width/1000<ten(-14)
    # A witness ball about each measured winner lies inside B_(9 e R).
    assert 8+F(1,100)<radius_multiplier
    assert ratio < F(1,100)
    assert (2*arb(3).sqrt()*(1+arb(200)/99)
            +2*(2*(arb(1)/100+2*arb.pi()/arb(3).sqrt())).sqrt()) < 16
    witness=F(1,16384*10**6)-local_transfer
    assert witness>0 and witness**2>12*ratio
    fit=xi/radius_multiplier**2-local_transfer
    assert fit>0 and fit**2>16**2*ratio
    return True


def tilt_orientation_guard(e,radius,density_floor):
    # B1 binary cap comparison certified by local inversion.
    drift=DELTA_RATE*e/(density_floor*radius**2)
    slack=5*ten(-13)-drift
    assert slack>0 and slack**2>4*TILT_RATE*e/(density_floor*radius)
    return True


def check_composed():
    ctx.prec=128
    radius=arb("14.028")
    assert (-radius*radius/2).exp()/(2*arb.pi())>arb("2.9e-44")
    assert arb.pi()>arb("3.14")
    centered_buffer=arb(".52")
    assert (-centered_buffer**2/2).exp()/(2*arb.pi())>arb(".13")
    assert F(51,100)+3*16*NEAR<F(52,100)
    assert 6*16*NEAR*17<ten(-14)
    src=getsource(base.check_pinning)
    for old,new in (
        ("(ten(54))**2 * e <= mismatch**2",
         "4*F(12,5)*8400*E_B_RATE*e<(mismatch-5*ten(13)*e)**2"),
        ("(ten(54))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),
        ("(ten(54))**2*e<mismatch**2",
         "4*F(12,5)*8400*E_B_RATE*e<(mismatch-5*ten(13)*e)**2"),
        ('("ten(-128)", "ten(-44)")','("ten(-128)", "F(29,10)*ten(-44)")'),
        ('4 * e * upper_binary_scale * 40**2 * (1 + 67 * 16)',
         '4 * max(e*LAUNCH_RADIUS*103/10000,FAR_PATCH*1013/4096,NEAR_PATCH*103/1024)*20**2'),
        ('"2 * e * LAUNCH_RADIUS <= ten(-144)"',
         '"2 * e * LAUNCH_RADIUS < ten(-20)"'),
        ("root_E_loc=ten(-210)","root_E_loc=4*ten(-113)"),
        ("return root_pin,target,2*A,H","return root_pin,target,2*A,H,price,pivot"),
        ("root_pin, target, total_annular, shell_height = scope",
         "root_pin, target, total_annular, shell_height, price, pivot = scope"),
        ("aa, check_patches=patch_check, check_local_chart=local_chart_check,",
         "aa, check_patches=patch_check, check_local_chart=local_chart_check, check_binary_fit=check_binary_fit,"),
        ("    assert root_pin < F(2,1000)*target",
         """    assert root_pin < F(1,2)*target
    assert price == 2*ten(56)*e**2 and pivot == F(83,10)*ten(-58)
    assert root_pin < F(43,100)*target"""),
        ('total_annular < ten(-220)*target**2','total_annular < ten(-74)*target**2'),
        ("shell_height < ten(-185)", "shell_height < ten(-87)"),
        ('Complete added noise range: 1e-389 < e <= 1e-375.',
         'Complete added noise range: 1e-368 < e <= 1e-172.'),
    ):
        src=revise_once(src,old,new)

    # Shrink launch, observation and centered ternary scales together.
    src=revise_once(src,'("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(210)")',
                       '("LAUNCH_RADIUS >= ten(360)", "LAUNCH_RADIUS >= ten(115)")')
    src=revise_once(src,'("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)")',
        '''("(ten(-23) / 256)", "(F(32,10)*ten(-14) / 256)"),
        ("ten(44) < (16 * ten(203))**2 * ternary_lambda**5", "tilt_fit_guard(e, CENTER_MODEL, F(32,10)*ten(-14))")''')
    assert src.count("ten(209)")==2 and src.count("ten(210)")==2
    src=src.replace("ten(209)","ARM").replace('"OBSERVATION_RADIUS": ten(210)','"OBSERVATION_RADIUS": OBSERVATION').replace("OBSERVATION_RADIUS=ten(210)","OBSERVATION_RADIUS=OBSERVATION")
    src=revise_once(src,'na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(319)")',
                        'na.PRICE_ADJUSTED_PINNING.replace("F(97,100)*ten(707)", "F(642,100)*ten(175)")')
    src=src.replace('CHART_SCALE=ten(150)','CHART_SCALE=CHART_SCALE').replace('"CHART_SCALE": ten(150)','"CHART_SCALE": CHART_SCALE')

    src=revise_once(src,'        ("320 / COARSE_DENSITY", "320 * 16384"),\n','')
    src=revise_once(src,'("16 * NEAR_PATCH * (456 * 10**8 + 67 * 101)",\n         "16 * NEAR_PATCH * ten(-17)")',
          '("16 * NEAR_PATCH * (456 * 10**8 + 67 * 101) * 2053**2 < ternary_lambda", "tilt_fit_guard(e,CENTER_MODEL,F(32,10)*ten(-14))")')
    # New cut depth, with the same pure join and stress bounds.
    orig=f"""("alpha = ten(-5)", "alpha = F(23,10)*ten(-5)"),"""
    repl=orig+"""
         ("depth = 4 * ten(-6) * patch", "depth = F(151,100)*ten(-30) if patch==FAR_PATCH else 4*ten(-6)*patch"),
         ("test_radius = patch / 20000", "test_radius = 5*ten(-24) if patch==FAR_PATCH else patch/20000"),
         ("mismatch < density_floor * COARSE_DENSITY * depth**2",
          "phase_depth(e,LOOSE_DEPTH if patch==FAR_PATCH else depth,density_floor,COARSE_DENSITY)"),
         ("mismatch < density_floor * (theta / 10 - 4 * NORMAL_ERROR) * test_radius**2",
          "tilt_orientation_guard(e,test_radius,density_floor)"),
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
    seed_replacement='("1800 * CHART_SEED * BINARY_CUT**2", "150*ten(-18)")'
    near_scale_replacement=repr(("ARM / 1024 > ten(203)", "ARM / 1024 > ten(98)"))
    long_force_replacement=repr(("6 * (4 * seed_error + 2 * short_calibration + force_error)",
        "6*(4*seed_error+2*short_calibration+force_error+2*ten(6)*(16*(ten(-23)+ten(-46)*ten(-20))+ten(-23)*ten(-20)+2*ten(6)*long_tail))"))
    short_tail_edit=repr(('short_tail = BINARY_CUT * positive_exp_tail(BINARY_CUT**2 / 6400)',
        'short_tail = BINARY_CUT * positive_exp_tail(BINARY_CUT**2 / 64,66)'))
    tail_margin_edit=repr(('assert short_tail < ten(-195) and long_tail < ten(-195)',
        'assert short_tail < ten(-23) and long_tail < ten(-195)'))
    src=revise_once(src,chart_source_marker,
          '[("16 * 20000**2", "16 * 25000**2"), '+seed_replacement+', '+long_force_replacement+', '+near_scale_replacement+', '+short_tail_edit+', '+tail_margin_edit+']')
    src=revise_once(src,orig,repl)
    src=revise_once(src,
        '"(F(1, 10) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 25000)"',
        '"(F(57, 100) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 25000)"')
    src=revise_once(src,"BINARY_XI=XI_BINARY, COARSE_DENSITY=DENSITY,",
        "BINARY_XI=XI_BINARY, BINARY_ALPHA=ALPHA_BINARY, COARSE_DENSITY=DENSITY,")

    src=revise_once(src,'{"NEAR_PATCH": NEAR, "FAR_PATCH": FAR, "COARSE_DENSITY": DENSITY,',
          '{"NEAR_PATCH": NEAR, "FAR_PATCH": FAR, "COARSE_DENSITY": DENSITY, "tilt_orientation_guard": tilt_orientation_guard, "phase_depth": phase_depth, "LOOSE_DEPTH": LOOSE_DEPTH,')
    src=revise_once(src,'scope.update(R_LAUNCH=R_LAUNCH, LAUNCH_EDITS=launch_edits)',
          'scope.update(R_LAUNCH=R_LAUNCH, LAUNCH_EDITS=launch_edits, tilt_fit_guard=tilt_fit_guard, CENTER_MODEL=CENTER_MODEL, PIVOT_MAX=PIVOT_MAX, PRICE_GAIN=PRICE_GAIN, E_B_RATE=E_B_RATE, phase_depth=phase_depth, LOOSE_DEPTH=LOOSE_DEPTH)')
    src=revise_once(src,'("2 * ten(7) * root_mismatch", "2300 * root_mismatch"),',
          '''("2 * ten(7) * root_mismatch", "PIVOT_MAX"),
        ("assert mismatch * 320 / COARSE_DENSITY < pivot**2", "assert PIVOT_MAX==pivot"),
        ("check_local_chart(e, price)", "price=PRICE_GAIN*e**2\\n    check_local_chart(e, price)"),''')
    src=revise_once(src,'        ("(3 * ten(133))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),',
          '        ("(3 * ten(133))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),\n'
          '        ("ten(-190) + 20 * e * BINARY_CUT**2", "200000*BINARY_CUT*positive_exp_tail(BINARY_CUT**2/64,66) + 20 * e * BINARY_CUT**2"),\n'
          '        ("720 * LAUNCH_SEED * BINARY_CUT**2", "40*F(15,10)*ten(-18)"),')
    src=revise_once(src,'    scope = vars(ts).copy()',
          '    composition = revise_once(composition, "    scope=vars(aa).copy()", "    scope=vars(aa).copy()\\n    scope.update(tilt_fit_guard=tilt_fit_guard, CENTER_MODEL=CENTER_MODEL, PIVOT_MAX=PIVOT_MAX, PRICE_GAIN=PRICE_GAIN, E_B_RATE=E_B_RATE)")\n'
          '    scope = vars(ts).copy()')
    src=revise_once(src,'    scope = vars(ts).copy()',
          '    composition = revise_once(composition, "    alpha = ten(-20)", "    alpha = ALPHA_LAUNCH")\n'
          '    composition = revise_once(composition, "aa.LAUNCH_SLOPE/400>ten(-20)", "aa.LAUNCH_SLOPE/400>ALPHA_LAUNCH")\n'
          '    composition = revise_once(composition, "assert direction<amplitude/100 and intrinsic<amplitude*R/100", "assert direction<ten(-10) and direction<amplitude/100 and intrinsic<amplitude*R/100")\n'
          '    scope = vars(ts).copy()\n'
          '    scope.update(ALPHA_LAUNCH=ALPHA_LAUNCH)')
    src=revise_once(src,'print("Pinning coefficient / fit tolerance < 1/500.")',
          'print("Pinning linear coefficient below half the fit target.")\n'
          '    print("Pinning / target (display only):", float(root_pin/target))')
    phase=getsource(base.check_phase_parameters).partition("    alpha = ten(-20)")[0]
    phase=revise_once(phase,"assert XI_BINARY < DENSITY/100**2",
        "assert XI_BINARY < DENSITY*ALPHA_BINARY**2")
    phase=revise_once(phase,"(F(1,10)-F(1,100))/1024",
        "(F(57,100)-ALPHA_BINARY)/1024")
    phase=revise_once(phase,"ALPHA_NEAR*ten(203)>4",
        "ALPHA_NEAR*CENTER_MODEL>4")
    # The coarea comparator replaces the old centered CT1 width
    # budget; apply its actual fitted-window error at the onset.
    phase=revise_once(phase,
        '    factor=6*F(22,7)*ten(-20)+F(3,2)*ten(23)*F(22,7)**2*h**2\n'
        '    factor+=67*(center+h+e)\n'
        '    assert factor < ten(-17)\n'
        '    assert length*2053**2*ten(-17) < (XI_NEAR/256)**2/(2*ten(20))',
        '    assert tilt_fit_guard(e,CENTER_MODEL,XI_NEAR)')
    phase += """
    alpha = ALPHA_LAUNCH
    assert XI_LAUNCH < F(1,400)*alpha**2 and alpha*R_LAUNCH > 4
    assert ALPHA_LAUNCH<LAUNCH_SLOPE/400
    assert triple_launch_fit_guard(e,R_LAUNCH,XI_LAUNCH)
    assert e*(8*R_LAUNCH+1)*4 < ten(-14)
    assert 2*e*R_LAUNCH < ten(-20)
    assert D_UPPER < D_ROOT**2
    assert 2300**2 > 320/DENSITY and 16*e < 2300*D_ROOT
"""
    coarse=getsource(base.coarse_binary_support)
    for old,new in (
        ("ten(55), ten(-3), ten(4)","ten(36), 7*ten(-8), BINARY_CUT"),
        ("upper = 2*ten(149)","upper = F(16,10)*ten(111)+ten(109)"),
        ("residual = ten(-371)","residual = 2*ten(-170)"),
        ("root = 3*ten(-31)","root = 7*ten(-26)"),
        ("174**2 > M and 347**2 > 4*M+1","14**2 > M and 28**2 > 4*M+1"),
        ("4*174+M*(8*347+50)","4*14+M*(8*28+50)"),
        ("area < F(16, 10)*ten(-18) < 18*ten(-27)*half_cut**2","area < F(15,10)*ten(-18)"),
    ):
        coarse=revise_once(coarse,old,new)
    closed_support=revise_once(getsource(base.check_quadratic_support),
        "2*(4*ten(55))/parameter<=F(2,100)","2*(4*ten(36))/parameter<=F(2,100)")
    closed_support=revise_once(closed_support,
        "<2*ten(-6)", "<7*ten(-8)")
    closed_support=revise_once(closed_support,
        "(1+2*ten(-6))", "(1+7*ten(-8))")
    closed_support=revise_once(closed_support,
        "(8*ten(-8))**3", "(F(64,10)*ten(-8))**3")
    closed_support=revise_once(closed_support,
        "ten(-7)**4", "(2*ten(-12))**4")
    closed_support=revise_once(closed_support,
        "8*ten(-8)+2*ten(-7)<3*ten(-7)", "F(64,10)*ten(-8)+4*ten(-12)<F(65,10)*ten(-8)")
    closed_support=closed_support.replace("3*ten(-7)", "F(65,10)*ten(-8)")
    scope=vars(base).copy()
    scope.update(N=N,D_UPPER=D_UPPER,D_ROOT=D_ROOT,NEAR=NEAR,FAR=FAR,
                 check_binary_fit=check_binary_fit,XI_BINARY=XI_BINARY,ALPHA_BINARY=ALPHA_BINARY,R_LAUNCH=LAUNCH,
                 TILT_RATE=TILT_RATE,DELTA_RATE=DELTA_RATE,tilt_fit_guard=tilt_fit_guard,
                 tilt_orientation_guard=tilt_orientation_guard,CENTER_MODEL=CENTER_MODEL,
                 ARM=ARM,OBSERVATION=OBSERVATION,CHART_SCALE=CHART_SCALE,PRICE_RATE=PRICE_RATE,
                 PIVOT_MAX=PIVOT_MAX,PRICE_GAIN=PRICE_GAIN,E_B_RATE=E_B_RATE,BINARY_CUT=BINARY_CUT,
                 XI_LAUNCH=XI_LAUNCH,ALPHA_LAUNCH=ALPHA_LAUNCH,LAUNCH_SLOPE=LAUNCH_SLOPE,triple_launch_fit_guard=triple_launch_fit_guard,phase_depth=phase_depth,LOOSE_DEPTH=LOOSE_DEPTH)
    exec(compile(closed_support,"<short anchored binary collar>","exec"),scope)
    exec(compile(phase,"<direct launch tests, phase density guard>","exec"),scope)
    exec(compile(coarse,"<AF5 residual at the new noise>","exec"),scope)
    exec(compile(src,"<updated physical patches and composed comparison>","exec"),scope)
    with patch.multiple(base.aa,BINARY_SCALE=BINARY_SCALE,BINARY_CUT=BINARY_CUT,LAUNCH_SLOPE=LAUNCH_SLOPE):
        scope["check_pinning"]()
    from check_three_cell_weighted_exterior_seed import check as old_exterior
    exterior=getsource(old_exterior)
    a=exterior.index("    # The original CF4 price proof")
    b=exterior.index("    assert (-(arb(12)**2)",a)
    exterior=exterior[:a]+exterior[b:]
    exterior=revise_once(exterior,'    assert d<density*arb("1e-16")**2*arb("1e-33")\n'
                         '    assert d<density*q*q*arb("2e-74")',
                         '''    # Two inverted-pair tests replace these old scalar mismatch bounds.
    assert start/arb(290).sqrt()-b>2*q
    assert (arb(9)/2)/arb(290).sqrt()>2*arb("1e-16")''')
    exterior=revise_once(exterior,'    print("Exterior seed, weighted repair, and propagation pass at d <= 1e-85.")',
          '    print("Inverted exterior seeds, weighted repair and propagation pass.")')
    escope=dict(old_exterior.__globals__)
    exec(compile(exterior,"<inverted seed geometric and volume guards>","exec"),escope)
    e=ten(-N)
    assert D_UPPER<ten(-8) and PRICE_GAIN*e<ten(-20)
    for radius,floor in ((ten(-16),ten(-33)),(F(5,10000),2*ten(-74))):
        expected_wrong=floor*radius**2/(2*16384)
        prism=F(13,100)*radius/16
        assert DELTA_RATE*e<expected_wrong and D_UPPER<prism/2
        assert expected_wrong*prism/2>TILT_RATE*e
    escope["check"]()



def main():
    from check_three_cell_near_one_relative_curvature import (
        RELATIVE_PINNING, RELATIVE_WEIGHT, check_constants,
    )
    check_constants()
    check_first_packing()
    check_second_packing()
    check_cut_geometry()
    check_pressure_and_pivot()
    with patch.multiple(base.na, QUADRATIC_TANGENTIAL_WEIGHT=RELATIVE_WEIGHT,
                        PRICE_ADJUSTED_PINNING=RELATIVE_PINNING):
        check_composed()


if __name__=="__main__":
    main()
