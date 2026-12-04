#!/usr/bin/env python3
"""Replay the earlier outer cutoff and through-crossing shell fit."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

from flint import arb, ctx
import check_three_cell_near_one_narrow_annulus as na
from check_three_cell_near_one_launch_force_margin import revise_once

ts=na.ts
tw=na.tw
bc=na.bc
ten=ts.aa.ten

OLD_HEIGHT = """    H=ten(12)*Z
    assert ledger < H < R/32
    assert pivot<F(1,4) and e*R<ten(-20) and R>=ten(9)"""

CROSSING_FIT_HEIGHT = """    H_old=ten(12)*Z
    assert ledger < H_old < R/100000
    assert apex_ratio+6*H_old/R<F(1,1000)
    assert 2*(2*direction/amplitude+3*angle+5*H_old/R)<F(1,10)
    fitted_direction=ten(10)*(root_E_loc+E_loc+excitation*R+R**3*q)+5*H_old/R
    H=20*(1+4*W**2)*root_E_loc+2*W*fitted_direction
    assert F(1,4)-F(1,1000)-H_old/R>F(1,5)
    assert F(13,50)+F(1,1000)<F(1,3)
    assert 1+F(101,100)*(selection+B)<2*selection
    assert (1+slope**2)/F(99,100)<2 and 2*W<=selection/4
    assert taper/2+6*(D+H+1)+H<W
    assert F(13,50)+F(1,1000)<Q/R
    assert H<R/32
    assert pivot<F(1,4) and e*R<ten(-20) and R>=ten(9)"""

SHORT_BUFFER = F(1,100)
START = 5
TRANSITION_LENGTH = 9


def check_ct1_and_exterior(e):
    one=arb(1)
    rho=one-e**2/2
    phi0=bc.normal_pdf(arb(0))
    assert phi0<arb(".4")
    assert (arb(5)/(2*arb(2).sqrt())).erf()/2>arb(".49")
    # Keep the first ten physical units for a one-sided interval, and
    # estimate the standardized inward drift at every retained point.
    assert 1-arb(-50).exp()>arb(".999")
    assert (arb(".01")+10*e)/(1+rho)<arb(".0051")
    assert arb(".999")*(arb(".49")-arb(".0051"))>arb(".48")
    assert e<=arb("1e-6") and arb(".01")/e>10
    assert 1-arb("-.01").exp()>arb(".009")
    assert arb(".009")**2*(-one/2+rho/(1+rho)*100).exp()>arb(".48")
    assert (-one/2).exp()>arb(".48")
    # Exterior bound starts at s=5. The cutoff derivative uses width 9.
    assert bc.normal_pdf(arb(".005"))>arb(".39")
    assert 2*F(39,100)*START-1==F(29,10)
    z=arb("2.9")
    compression=one/8-one/(4*rho*START**2)
    assert compression*(1-e**2*START**2/8)>one/9
    merge_profile=arb(".98")*arb(".005")/2
    merge_squared=arb(".98")*((arb(".48")-arb(".005"))*z-arb("1.28"))/2
    merge_squared-=arb(".02")*arb(".64")+one/4000
    assert merge_profile>arb(".002449")
    assert merge_squared>arb(".03472")
    assert 2*(12*arb.pi()+46/arb(START)**2)<80
    assert arb(".98")-one/10000>arb(".97989")


def check_earlier_cutoff():
    ctx.prec=160
    bounds=getsource(bc.anchor_bounds)
    bounds=revise_once(bounds,'arb("1.5e-19")','arb("4.5e-7")')
    bounds=revise_once(bounds,'arb("2e-10")','arb(600)')
    comp=getsource(bc.comparison)
    comp=revise_once(comp,'anchor_bounds(radius,e,arb("1e-8"))','anchor_bounds(arb(5),e,arb("1e-8"))')
    comp=revise_once(comp,'arb(700900),arb("2e-10")','arb(700900),arb(600)')
    comp=revise_once(comp,'15*720*(12/radius**2)**6*e**10','15*720*80000**6*e**10')
    comp=revise_once(comp,'50000*720*(2000/radius**2)**6*e**10','50000*720*50000**6*e**10')
    comp=revise_once(comp,'arb(".05065")','arb(".03472")')
    comp=revise_once(comp,'arb(".00245")','arb(".002449")')
    comp=revise_once(comp,'arb(".9799")','arb(".97989")')
    comp=revise_once(comp,'840*normal_pdf(radius)/radius','840*normal_pdf(arb(5))/5')
    comp=revise_once(comp,'5/radius**2','5/arb(5)**2')
    comp=revise_once(comp,'assert core>one/512 and outer>one/512','assert core>one/512 and outer>one/1024')
    scope=vars(bc).copy()
    exec(compile(bounds+comp,"<earlier outer comparison>","exec"),scope)

    radius,e,delta,height=arb(9),arb("1e-18"),arb(64)/10**10,arb("1e-4")
    check_ct1_and_exterior(e)
    bc.constants(radius,e)
    bc.core_constants(e,arb("1e-8"))
    assert (-(height**2)/2).exp()>arb(".9999")
    assert (6*radius*delta).exp()<arb("1.0001")
    return scope["comparison"](radius,e,delta,height)


def check_physical_densities(near_patch,far_patch):
    exp_lower=F(23,10)
    terms=sum(exp_lower**j/factorial(j) for j in range(21))
    tail=exp_lower**21/(factorial(21)*(1-exp_lower/22))
    assert terms+tail<10
    assert sum(F(37,20)**j/factorial(j) for j in range(7))>F(44,7)
    assert F(44,7)/(1-F(51,100)**2/2)<F(100,13)
    near_depth=4*ten(-6)*near_patch
    far_depth=4*ten(-6)*far_patch
    apex=2*near_depth
    interval_end=START+TRANSITION_LENGTH+SHORT_BUFFER
    annular_radius=F(14022,1000)
    segment=F(14025,1000)
    chart_radius=F(14026,1000)
    depth_radius=F(14027,1000)
    density_radius=F(14028,1000)
    assert density_radius**2/2+F(37,20)<44*exp_lower
    assert F(1,2)+16*near_patch+2*near_depth<F(51,100)
    assert F(1,2)-apex>far_patch
    assert chart_radius+16*far_patch+far_depth<depth_radius
    assert depth_radius+far_depth<density_radius
    assert chart_radius+far_patch/20000<density_radius
    assert segment+4*far_depth+5*apex<chart_radius
    assert (interval_end+2*far_depth)**2+(F(9,16)+2*far_depth)**2<annular_radius**2
    assert annular_radius+apex<segment<chart_radius
    assert (START+TRANSITION_LENGTH)-(1+F(1,16)**2)*START>SHORT_BUFFER


def main():
    near_patch=F(24,10)*ten(-90)
    far_patch=3*ten(-58)
    check_physical_densities(near_patch,far_patch)
    comparison=check_earlier_cutoff()

    patches=revise_once(getsource(ts.aa.check_patches),"ten(-128)","ten(-44)")
    patches=revise_once(patches,"ten(-2)), (FAR_PATCH","F(13,100)), (FAR_PATCH")
    patch_scope=vars(ts.aa).copy()
    patch_scope["FAR_PATCH"]=far_patch
    patch_scope["NEAR_PATCH"]=near_patch
    exec(compile(patches,"<phase density in narrowed physical chart>","exec"),patch_scope)

    packing=revise_once(getsource(ts.aa.check_sharp_packing),
                         "(5 * (n_min + 1))**200","(25 * (n_min + 1))**100")
    packing=revise_once(packing,"F(n_min + 2, n_min + 1)**200","F(n_min + 2, n_min + 1)**100")
    packing_scope=vars(ts.aa).copy()
    exec(compile(packing,"<sharper Gaussian-clock polynomial>","exec"),packing_scope)

    composition=getsource(ts.check_composition)
    composition=revise_once(composition,tw.OLD_WEIGHT,na.QUADRATIC_TANGENTIAL_WEIGHT)
    composition=revise_once(composition,"root_E_loc=ten(-300)","root_E_loc=ten(-350)")
    composition=revise_once(composition,tw.OLD_PINNING,na.PRICE_ADJUSTED_PINNING)
    composition=revise_once(composition,OLD_HEIGHT,CROSSING_FIT_HEIGHT)
    composition=revise_once(
        composition,"E=200*slope**2/R+slope*(e*R+R**2*q)",
        "E=200*slope**2/R+slope*(3*e*(pivot+2*e*R)*R+4*R**2*q)"
    )
    composition=revise_once(composition,"A=24*H**2/taper+48*lam*H*(taper+2*D)", """K=2*((nu+2*eta*(H+D))**2+2*eta)
    A=24*H**2/taper+30*nu*H*(taper+2*D)+36*K*(H+D)**2*(taper+2*D)""")
    composition+="\n    return root_pin, target, 2*A, H, H_old\n"
    scope=vars(ts).copy()
    exec(compile(composition,"<earlier cutoff and through-crossing fit>","exec"),scope)

    with (
        patch.object(ts.aa,"check_patches",patch_scope["check_patches"]),
        patch.object(ts.aa,"check_sharp_packing",packing_scope["check_sharp_packing"]),
        patch.object(ts.aa,"NEAR_PATCH",near_patch),
    ):
        root_pin,target,annular_error,height,height_old=scope["check_composition"](
            673,ten(-203),4*ten(-102),far_patch,ten(8),0
        )
    print("New relative cutoff coefficients:", comparison["relative_core_lower"],
          comparison["relative_exterior_lower"])
    assert arb(comparison["relative_core_lower"])>arb(".00201255")
    assert arb(comparison["relative_exterior_lower"])>arb(".00191650")
    assert root_pin<F(31,100)*target
    assert annular_error<ten(-430)*target**2
    assert height<6*ten(-272) and height_old<3*ten(190)
    print("Pinning coefficient / fit tolerance < 31/100.")
    print("New common shell height < 6e-272.")


if __name__=="__main__":
    main()
