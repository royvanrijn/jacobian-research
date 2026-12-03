#!/usr/bin/env python3
"""Replay the exact scalar budget for tapered near-one annular gluing."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_area_alignment as aa
from check_three_cell_near_one_launch_force_margin import revise_once

def check_composition(n, mismatch, root, far_patch, selection, kernel_coefficient):
    """Check the localized launch, gluing and pinning at one noise length."""
    ten=aa.ten
    e=ten(-n)
    assert (3*ten(133))**2*e<mismatch**2
    assert root**2>mismatch

    aa.check_binary_support()
    aa.check_physical_chart()
    aa.check_ternary_fit()
    aa.check_coarse_start(e)
    aa.check_sharp_packing(e,n)
    routine, marker, _ = getsource(aa.check_launch).partition("    # WP good-shell")
    if not marker:
        raise ValueError("The inherited launch changed its good-shell boundary")
    for old,new in (("mismatch = ten(-309)","mismatch = NEW_MISMATCH"),
                    ("root_mismatch = F(31, 10) * ten(-155)","root_mismatch = NEW_ROOT"),
                    ("pivot = 2 * ten(8) * root_mismatch","pivot = 2 * ten(7) * root_mismatch"),
                    ("assert force < ten(-8) * LAUNCH_SLOPE","assert force < ten(-4) * LAUNCH_SLOPE")):
        routine=revise_once(routine,old,new)
    routine+="    return pivot,price\n"
    scope=vars(aa).copy()
    R=F(401,100)*ten(469)
    scope.update(LAUNCH_SEED=ten(-27), LAUNCH_RADIUS=R, NEW_MISMATCH=mismatch,
                 NEW_ROOT=root, FAR_PATCH=far_patch)
    exec(compile(routine,"<launch before shell>","exec"),scope)
    with patch.object(aa, "FAR_PATCH", far_patch):
        pivot,price=scope["check_launch"](e,n)

    normal_error=2*ten(-4)*aa.LAUNCH_SLOPE/F(1,100)
    assert normal_error==aa.LAUNCH_SLOPE/50 < aa.LAUNCH_SLOPE/8
    assert aa.LAUNCH_SLOPE/400>ten(-20)
    normal = aa.LAUNCH_SLOPE/4+normal_error
    assert normal < aa.LAUNCH_SLOPE/3
    assert normal/(1-normal**2/2) < aa.LAUNCH_SLOPE
    alpha = ten(-20)
    assert F(1, 5)-2*alpha-3*alpha*aa.LAUNCH_SLOPE > 0
    assert F(1, 5)+3*alpha < F(1, 4)
    assert F(21, 5)-3*alpha > 4
    assert alpha < F(1, 32) and 4*ten(-27) < aa.BINARY_ALPHA

    W=selection/10
    taper=selection/100
    D=ten(3)
    B=2*ten(4)
    q=ten(-166666)
    assert F(5,2)**3>10 and 3*166666<D**2/2
    assert R>=800*selection and W>=100*(B+D)
    assert 1+W+F(101,100)*B<2*selection
    eta=e**2
    assert 1-e**2/4 >= F(99,100)
    nu=F(100,99)*e*(pivot+e*R/8)
    Q=F(21,80)*R
    assert 3*R*e<ten(-17) and pivot+e*R/8<F(1,2)
    assert nu*Q+eta*Q**2<F(1,4)
    regret_factor=628560*Q**2+36*ten(5)*Q+640
    pinning_loss=regret_factor*(kernel_coefficient*(nu+2*eta*Q)+20*eta)
    assert pinning_loss < F(499,1000) < F(1,2)
    excitation=e*(pivot+e*R)+price
    slope=aa.LAUNCH_SLOPE
    E=200*slope**2/R+slope*(e*R+R**2*q)
    E_loc=48000*selection*E/R
    root_E_loc=ten(-300)
    # This common root remains ample at the longer shell scale.
    assert E_loc<root_E_loc**2
    Z=root_E_loc+R*E_loc+excitation*R**2+R**4*q
    # Apply the force, moment and apex tests of NC1 directly.
    drift=excitation*R+R**3*q
    force=ten(4)*drift
    moment=ten(4)*(excitation*R**2+R**4*q)
    intrinsic=ten(6)*root_E_loc+ten(5)*excitation+ten(3)*R**4*q
    magnitude=26000*E_loc+ten(5)*drift
    direction=ten(5)*root_E_loc+ten(4)*excitation*R+ten(3)*R**3*q+slope
    amplitude=F(1,200)
    angle=(3*magnitude+force)/amplitude
    assert direction<amplitude/100 and intrinsic<amplitude*R/100
    assert angle<F(1,300) and 2*direction/amplitude+3*angle<F(3,100)
    apex_ratio=3*(intrinsic/(amplitude*R)+3*ten(-6)+2*direction/amplitude)
    assert apex_ratio<F(1,1000)
    assert F(13,50)+apex_ratio<F(21,80)
    ledger=400*(intrinsic+4*R*force+2*moment+R*force/8)
    ledger+=2600*R*(3*magnitude+force)
    H=ten(12)*Z
    assert ledger < H < R/32
    assert pivot<F(1,4) and e*R<ten(-20) and R>=ten(9)
    assert F(1,5)<F(11,50)<F(6,25)<F(1,4)<F(13,50)<F(7,25)<F(3,10)
    assert 40 < 200 and F(12,25)<1 and F(16,25)<1
    far_depth=4*ten(-6)*far_patch
    assert (23+far_depth)**2+(12*far_depth)**2<24**2
    assert (F(45,2)+2*far_depth)**2+(F(9,16)+2*far_depth)**2<F(229,10)**2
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
    print(f"Inherited localization, the longer shell and tapered pinning pass at e <= 10^-{n}.")
    print("The pinned-cut square root is below 51*10^-54.")


def check_weighted_interaction():
    """Verify the rational constants in the Euclidean interaction estimate."""
    x = F(3, 2)
    assert 2 * F(199, 500)**2 * F(22, 7) < 1
    gaussian_integral = sum(
        (-1)**j * x**(2*j+1) / (2**j * factorial(j) * (2*j+1))
        for j in range(6)
    )
    assert F(199, 500) * gaussian_integral > F(43, 100)
    exp_one_lower = sum(F(1, factorial(j)) for j in range(4))
    assert 27 / (4 * exp_one_lower) < F(8, 5)**2
    threshold = F(3, 4)
    margin = F(43, 200)
    thin = 4 * threshold / (3 * margin)
    deep = 1 / margin
    assert 4 * F(8, 5) * (thin + deep) == F(2560, 43) < 60


def main():
    ten = aa.ten
    check_composition(818, F(31, 10)*ten(-276), F(177, 100)*ten(-138),
                      ten(-62), ten(130), 20000)
    check_weighted_interaction()
    check_composition(816, F(31, 10)*ten(-275), F(557, 100)*ten(-138),
                      ten(-61), ten(136), 60)


if __name__=="__main__":
    main()
