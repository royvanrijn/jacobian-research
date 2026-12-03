#!/usr/bin/env python3
"""Replay the price-adjusted repair and exact tangential pinning."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_tangential_weight as tw
from check_three_cell_near_one_launch_force_margin import revise_once

ts = tw.ts
ten = ts.aa.ten

PRICE_ADJUSTED_PINNING = """    mass_prefactor=F(97,100)*ten(707)
    assert 8*ten(6)*Q**3<mass_prefactor**2
    # Absorb the quadratic repair using the same actual support radius.
    assert 2*ten(30)*e**3*mass_prefactor**2<F(1,4)
    assert price<e and e*(1+pivot+e*R/8)<ten(-6)
    root_pin=2*mass_prefactor*(6*price+weighted_error+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert root_pin<target/2
    assert 2*A<(target/2)**2"""


def check_repair_constants():
    # log p'' and (log p')² in the UR2 density quotient.
    assert (18+40**2)*32*64<ten(7)
    assert 3*ten(7)+2*ten(4)<4*ten(7)
    field_bound=ten(10)
    norm_ratio=8*F(3,2)
    normalized_cost=4*(2*ten(7)*field_bound**2*128
                       +2*ten(6)*field_bound*norm_ratio)
    assert normalized_cost<2*ten(30)
    assert 4*F(3,2)==6


def check_compact_chart(far_patch):
    exponent=F(23,10)
    terms=sum(exponent**j/factorial(j) for j in range(21))
    tail=exponent**21/(factorial(21)*(1-exponent/22))
    assert terms+tail<10
    assert sum(F(37,20)**j/factorial(j) for j in range(7))>F(44,7)
    far_depth=4*ten(-6)*far_patch
    apex=8*ten(-106)
    annular_radius=F(22509,1000)
    segment=F(2251,100)
    chart_radius=F(22511,1000)
    depth_radius=F(22512,1000)
    density_radius=F(22513,1000)
    assert density_radius**2/2+F(37,20)<111*exponent
    assert chart_radius+16*far_patch+far_depth<depth_radius
    assert depth_radius+far_depth<density_radius
    assert chart_radius+far_patch/20000<density_radius
    assert segment+4*far_depth+5*apex<chart_radius
    assert (F(45,2)+2*far_depth)**2+(F(9,16)+2*far_depth)**2<annular_radius**2
    assert annular_radius+apex<segment<chart_radius


def main():
    far_patch=3*ten(-58)
    check_repair_constants()
    check_compact_chart(far_patch)

    patches=revise_once(getsource(ts.aa.check_patches),"ten(-128)","ten(-111)")
    patch_scope=vars(ts.aa).copy()
    patch_scope["FAR_PATCH"]=far_patch
    exec(compile(patches,"<compact-chart density range>","exec"),patch_scope)

    composition=getsource(ts.check_composition)
    composition=revise_once(composition,tw.OLD_WEIGHT,tw.TANGENTIAL_WEIGHT)
    composition=revise_once(composition,"root_E_loc=ten(-300)","root_E_loc=ten(-200)")
    composition=revise_once(composition,tw.OLD_PINNING,PRICE_ADJUSTED_PINNING)
    composition+="\n    return root_pin, target, 2*A, H\n"
    scope=vars(ts).copy()
    exec(compile(composition,"<price-adjusted gluing>","exec"),scope)

    with patch.object(ts.aa,"check_patches",patch_scope["check_patches"]):
        root_pin,target,annular_error,height=scope["check_composition"](
            765,ten(-249),4*ten(-125),far_patch,ten(265),0
        )
    assert root_pin<ten(-65)*target
    assert annular_error<ten(-6)*target**2
    assert height<3*ten(75)
    print("Stationary repair and annular gluing retain the common fitted chart.")


if __name__=="__main__":
    main()
