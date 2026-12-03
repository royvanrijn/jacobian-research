#!/usr/bin/env python3
"""Replay the exact scalar budget for tapered near-one annular gluing."""
from fractions import Fraction as F
from inspect import getsource

import check_three_cell_near_one_area_alignment as aa
from check_three_cell_near_one_launch_force_margin import revise_once

def main():
    ten=aa.ten
    n=849
    e=ten(-n)
    mismatch=ten(-291)
    root=F(16,5)*ten(-146)
    assert (3*ten(133))**2*e<mismatch**2
    assert root**2>mismatch

    aa.check_binary_support()
    aa.check_physical_chart()
    aa.check_ternary_fit()
    aa.check_coarse_start(e)
    aa.check_sharp_packing(e,n)
    routine=getsource(aa.check_launch).split("    # WP good-shell")[0]
    for old,new in (("mismatch = ten(-309)","mismatch = NEW_MISMATCH"),
                    ("root_mismatch = F(31, 10) * ten(-155)","root_mismatch = NEW_ROOT"),
                    ("assert force < ten(-8) * LAUNCH_SLOPE","assert force < ten(-4) * LAUNCH_SLOPE")):
        routine=revise_once(routine,old,new)
    routine+="    return pivot,price\n"
    scope=vars(aa).copy()
    R=F(401,100)*ten(469)
    scope.update(LAUNCH_SEED=ten(-27),LAUNCH_RADIUS=R,NEW_MISMATCH=mismatch,NEW_ROOT=root)
    exec(compile(routine,"<launch before shell>","exec"),scope)
    pivot,price=scope["check_launch"](e,n)

    normal_error=2*ten(-4)*aa.LAUNCH_SLOPE/F(1,100)
    assert normal_error==aa.LAUNCH_SLOPE/50 < aa.LAUNCH_SLOPE/8
    assert aa.LAUNCH_SLOPE/400>ten(-20)
    assert (aa.LAUNCH_SLOPE/4+normal_error)<aa.LAUNCH_SLOPE/3

    selection=ten(55)
    W=selection/10
    taper=selection/100
    D=ten(3)
    B=2*ten(4)
    q=ten(-166666)
    assert F(5,2)**3>10 and 3*166666<D**2/2
    assert R>=100*selection and W>=100*(B+D)
    assert 1+W+F(101,100)*B<2*selection
    eta=e**2
    nu=2*e*(pivot+e*R/8)
    Q=3*R
    assert Q*e<ten(-17) and pivot+e*R/8<F(1,2)
    assert nu*Q+eta*Q**2<F(1,4)
    assert (nu+eta*Q)*Q**2<ten(-13)
    excitation=e*(pivot+e*R)+price
    slope=aa.LAUNCH_SLOPE
    E=200*slope**2/R+slope*(e*R+R**2*q)
    E_loc=480*selection*E/R
    root_E_loc=ten(-300)
    # This common root remains ample at the longer shell scale.
    assert E_loc<root_E_loc**2
    Z=root_E_loc+R*E_loc+excitation*R**2+R**4*q
    assert slope+Z<ten(-10)
    H=ten(12)*Z
    assert H<2*ten(-30)
    assert taper>8*(D+H+1)
    assert taper+10*(D+H+1)<W and 1000*(taper+W+H+D+1)<R
    lam=(nu+eta*(H+D))*(H+D)
    assert lam<F(1,2)
    assert 6*F(22,7)**2*F(2,5)<24
    A=24*H**2/taper+48*lam*H*(taper+2*D)
    radius_power=3*ten(704)
    assert R**3<radius_power**2
    root_pin=4*15000*radius_power*(2*ten(19)*e+4*nu+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert root_pin<target/2
    assert 16*A<target**2
    print("Inherited localization, longer shell and tapered pinning pass at e <= 10^-849.")
    print("The pinned-cut square root is below 51*10^-54.")


if __name__=="__main__":
    main()
