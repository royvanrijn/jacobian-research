#!/usr/bin/env python3
"""Replay the narrower cutoff collar and quadratic tangential pinning."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

from flint import arb, ctx
import check_three_cell_explicit_binary_comparison as bc
import check_three_cell_near_one_tangential_weight as tw
from check_three_cell_near_one_launch_force_margin import revise_once

ts=tw.ts
ten=ts.aa.ten

QUADRATIC_TANGENTIAL_WEIGHT = """    midpoint_radius=Q+D/2
    affine=nu*midpoint_radius
    radial=eta*midpoint_radius**2
    assert affine+radial<F(1,10)
    assert F(2,3)*F(1,10)+F(1,2)*F(1,10)**2<F(1,12)
    assert 2*F(1,2)**2/F(99,100)<2
    slope_sum=2*nu+4*eta*midpoint_radius+3*nu**2*midpoint_radius
    slope_sum+=8*eta*nu*midpoint_radius**2+F(16,3)*eta**2*midpoint_radius**3
    weighted_error=slope_sum+2*(affine+radial)**3+8*q"""

PRICE_ADJUSTED_PINNING = """    mass_prefactor=F(97,100)*ten(707)
    assert 8*ten(6)*Q**3<mass_prefactor**2
    assert 2*ten(30)*e**3*mass_prefactor**2<F(1,4)
    assert price<e and e*(1+pivot+e*R/8)<ten(-6)
    root_pin=2*mass_prefactor*(6*price+weighted_error+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert root_pin<target/2
    assert 2*A<(target/2)**2"""


def check_buffer_and_density(far_patch):
    exp_lower=F(23,10)
    terms=sum(exp_lower**j/factorial(j) for j in range(21))
    tail=exp_lower**21/(factorial(21)*(1-exp_lower/22))
    assert terms+tail<10
    assert sum(F(37,20)**j/factorial(j) for j in range(7))>F(44,7)
    far_depth=4*ten(-6)*far_patch
    apex=8*ten(-98)
    interval_end=F(1801,100)
    annular_radius=F(1802,100)
    segment=F(18025,1000)
    chart_radius=F(18026,1000)
    depth_radius=F(18027,1000)
    density_radius=F(18028,1000)
    assert density_radius**2/2+F(37,20)<72*exp_lower
    assert chart_radius+16*far_patch+far_depth<depth_radius
    assert depth_radius+far_depth<density_radius
    assert chart_radius+far_patch/20000<density_radius
    assert segment+4*far_depth+5*apex<chart_radius
    assert (interval_end+2*far_depth)**2+(F(9,16)+2*far_depth)**2<annular_radius**2
    assert annular_radius+apex<segment<chart_radius
    buffer=interval_end-18
    assert buffer==F(1,100)
    assert 14*ten(-6)**2<buffer/2 and F(9,20)>buffer
    assert buffer**2/8==F(1,80000)
    assert buffer**2/5==F(1,50000)


def check_shortened_relative_comparison():
    ctx.prec=130
    routine=getsource(bc.comparison)
    routine=revise_once(routine,"15*720*(12/radius**2)**6*e**10","15*720*80000**6*e**10")
    routine=revise_once(routine,"50000*720*(2000/radius**2)**6*e**10","50000*720*50000**6*e**10")
    scope=vars(bc).copy()
    exec(compile(routine,"<shortened annular buffers>","exec"),scope)

    radius,e,delta,height=arb(9),arb("1e-6"),arb(64)/10**10,arb("1e-4")
    bc.constants(radius,e)
    bc.core_constants(e,arb("1e-8"))
    assert (-(height**2)/2).exp()>arb(".9999")
    assert (6*radius*delta).exp()<arb("1.0001")
    result = scope["comparison"](radius, e, delta, height)
    assert arb(result["relative_core_lower"]) > arb("0.00201255")
    assert arb(result["relative_exterior_lower"]) > arb("0.00217421")
    return result


def main():
    far_patch=3*ten(-58)
    check_buffer_and_density(far_patch)
    short_comparison=check_shortened_relative_comparison()

    patches=revise_once(getsource(ts.aa.check_patches),"ten(-128)","ten(-72)")
    patch_scope=vars(ts.aa).copy()
    patch_scope["FAR_PATCH"]=far_patch
    patch_scope["NEAR_PATCH"]=ten(-92)
    exec(compile(patches,"<phase density in narrowed physical chart>","exec"),patch_scope)

    packing=revise_once(getsource(ts.aa.check_sharp_packing),
                         "(5 * (n_min + 1))**200","(25 * (n_min + 1))**100")
    packing=revise_once(packing,"F(n_min + 2, n_min + 1)**200","F(n_min + 2, n_min + 1)**100")
    packing_scope=vars(ts.aa).copy()
    exec(compile(packing,"<sharper Gaussian-clock polynomial>","exec"),packing_scope)

    composition=getsource(ts.check_composition)
    composition=revise_once(composition,tw.OLD_WEIGHT,QUADRATIC_TANGENTIAL_WEIGHT)
    composition=revise_once(composition,"root_E_loc=ten(-300)","root_E_loc=ten(-150)")
    composition=revise_once(composition,tw.OLD_PINNING,PRICE_ADJUSTED_PINNING)
    composition=revise_once(
        composition,"E=200*slope**2/R+slope*(e*R+R**2*q)",
        """assert F(13,50)+3*ten(-20)<1
    assert R/25+F(3,4)<R
    assert F(11,50)-F(1,5)>ten(-6) and F(21,5)-F(3,10)>ten(-6)
    assert F(1,32)-3*ten(-20)>ten(-6)
    assert (R*ten(-6))**2/2>500000
    E=200*slope**2/R+slope*(3*e*(pivot+2*e*R)*R+4*R**2*q)"""
    )
    composition=revise_once(composition,"A=24*H**2/taper+48*lam*H*(taper+2*D)", """K=2*((nu+2*eta*(H+D))**2+2*eta)
    assert F(22,7)/16<1 and 72*F(2,5)<30
    A=24*H**2/taper+30*nu*H*(taper+2*D)+36*K*(H+D)**2*(taper+2*D)""")
    composition+="\n    return root_pin, target, 2*A, H\n"
    scope=vars(ts).copy()
    exec(compile(composition,"<quadratic tangential pinning and local shell forcing>","exec"),scope)

    with (
        patch.object(ts.aa,"check_patches",patch_scope["check_patches"]),
        patch.object(ts.aa,"NEAR_PATCH",ten(-92)),
        patch.object(ts.aa,"check_sharp_packing",packing_scope["check_sharp_packing"]),
    ):
        root_pin,target,annular_error,height=scope["check_composition"](
            687,ten(-210),F(11,10)*ten(-105),far_patch,ten(460),0
        )
    print("Relative cutoff coefficients:", short_comparison["relative_core_lower"],
          short_comparison["relative_exterior_lower"])
    assert root_pin<9*ten(-19)*target
    assert annular_error<7*ten(-7)*target**2
    assert height<6*ten(172)
    print("Pinning coefficient / fit tolerance < 9e-19.")
    print("Annular square / fit tolerance squared < 7e-7.")


if __name__=="__main__":
    main()
