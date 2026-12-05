#!/usr/bin/env python3
"""Replay the unpriced local-gradient entrance."""

from fractions import Fraction as F
from inspect import getsource

import check_three_cell_near_one_coarse_bypass as bypass
import check_three_cell_near_one_clock_rebudget as clocks

base=clocks.ref
ten=base.ten
revise_once=base.revise_once
ENTRANCE_N=177
ALPHA=F(249,2000)
XI=F(94,10)*ten(-7)
PACK_SCALE=F(24,10)*ten(45)
ENTRANCE_LENGTH=ten(-48)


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
    # UR2 uses only V and DV. The older B is still used for volume inversion.
    assert 2*(14+4*1000)<ten(4)
    assert 32*40<2000
    assert 2000*ten(4)*8*F(1415,1000)*F(31,10)<ten(9)
    assert 2*F(22,7)<7
    scope["check_model_fit"](ENTRANCE_N,368,XI,PACK_SCALE,ENTRANCE_LENGTH,7*ten(9),ten(-23))

    # The unpriced UR1 one-label fill controls Xi at the
    # packed radius a=e S0. No initial simplex proximity.
    e=ten(-ENTRANCE_N)
    a=e*PACK_SCALE
    M=10*(368+1)
    assert a<ten(-17) and e*(1+M)<ten(-6)
    assert a*(M+2)<ten(-14)
    assert 2*F(22,7)*ten(9)*a<F(1,100)
    assert ENTRANCE_LENGTH*(M+1)<F(1,100)
    assert 1-ENTRANCE_LENGTH*(M+1)/2>F(99,100)
    assert 4/(F(99,100)*F(314,100)*ENTRANCE_LENGTH**2)<F(13,10)*ten(96)
    assert 8*F(6,5)*3*2*F(102,100)*6<360
    assert 360*PACK_SCALE*F(13,10)*ten(96)+10+40+8<F(113,100)*ten(144)
    assert 60*e<F(1,2)
    assert 2*(F(113,100)*ten(144)+60)<F(227,100)*ten(144)
    assert 34**2*10<108**2
    assert e <= ten(-177)
    perimeter_error=F(227,100)*ten(144)*e+108*F(3163,1000)*ten(-89)
    assert 20*e<ten(-8)
    assert 4*F(12,5)*8400*perimeter_error<(ten(-8)-20*e)**2
    print("Unpriced local-gradient clock gives d<1e-8 for e<=1e-177.")


if __name__=="__main__":
    check_first_packing()
