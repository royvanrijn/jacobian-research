#!/usr/bin/env python3
"""Replay the exact scalar budget with tangential midpoint comparison."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_tapered_shell as ts
from check_three_cell_near_one_launch_force_margin import revise_once


OLD_WEIGHT = """    assert nu*Q+eta*Q**2<F(1,4)
    regret_factor=628560*Q**2+36*ten(5)*Q+640
    pinning_loss=regret_factor*(kernel_coefficient*(nu+2*eta*Q)+20*eta)
    assert pinning_loss < F(499,1000) < F(1,2)"""

TANGENTIAL_WEIGHT = """    midpoint_radius=Q+D/2
    affine=nu*midpoint_radius
    radial=eta*midpoint_radius**2
    assert affine+radial<F(1,8)
    # The true |nu|^2/eta equals 2|apex_phys|^2/a_phys^2.
    assert 2*F(1,2)**2/F(99,100)<2
    weighted_error=2*nu+4*eta*midpoint_radius+2*(affine+radial)**2+8*q"""

OLD_PINNING = """    radius_power=3*ten(704)
    assert R**3<radius_power**2
    root_pin=4*15000*radius_power*(2*ten(19)*e+4*nu+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert root_pin<target/2
    assert 16*A<target**2"""

PINNING_AT_ACTUAL_SUPPORT = """    mass_prefactor=F(97,100)*ten(707)
    assert 8*ten(6)*Q**3<mass_prefactor**2
    volume_repair=2*ten(19)*e
    root_pin=F(4,3)*mass_prefactor*(volume_repair+weighted_error+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert weighted_error<2*ten(-101)*volume_repair
    assert root_pin<F(51,100)*target<F(3,5)*target
    assert F(4,3)*A<F(2,10**6)*target**2<(F(2,5)*target)**2"""


def check_density_and_chart(far_patch):
    """Bound the density needed up to the far-segment continuation."""
    ten = ts.aa.ten
    exponent = F(23, 10)
    terms = sum(exponent**j / factorial(j) for j in range(21))
    tail = exponent**21 / (factorial(21) * (1 - exponent / 22))
    assert terms + tail < 10
    assert sum(F(37, 20)**j / factorial(j) for j in range(7)) > F(44, 7)
    assert F(2301, 100)**2 / 2 + F(37, 20) < 116 * exponent

    far_depth = 4 * ten(-6) * far_patch
    apex = 8 * ten(-106)
    chart_radius = F(23001, 1000)
    depth_radius = F(23002, 1000)
    density_radius = F(2301, 100)
    assert chart_radius + 16 * far_patch + far_depth < depth_radius
    assert depth_radius + far_depth < density_radius
    assert chart_radius + far_patch / 20000 < density_radius
    assert 23 + 4 * far_depth + 5 * apex < chart_radius
    assert (F(45, 2) + 2 * far_depth)**2 + (F(9, 16) + 2 * far_depth)**2 < F(229, 10)**2
    assert F(229, 10) < 23 < chart_radius


def main():
    ten = ts.aa.ten
    far_patch = 3 * ten(-58)
    check_density_and_chart(far_patch)

    # Reuse the full launch and gluing budget. The textual substitutions
    # are exact and checked to match once, so an altered dependency fails.
    patches = revise_once(getsource(ts.aa.check_patches), "ten(-128)", "ten(-116)")
    patch_scope = vars(ts.aa).copy()
    patch_scope["FAR_PATCH"] = far_patch
    exec(compile(patches, "<shorter physical density range>", "exec"), patch_scope)

    composition = getsource(ts.check_composition)
    composition = revise_once(composition, OLD_WEIGHT, TANGENTIAL_WEIGHT)
    composition = revise_once(composition, "root_E_loc=ten(-300)", "root_E_loc=ten(-200)")
    composition = revise_once(composition, OLD_PINNING, PINNING_AT_ACTUAL_SUPPORT)
    composition_scope = vars(ts).copy()
    exec(compile(composition, "<tangential pinning and gluing>", "exec"), composition_scope)

    with patch.object(ts.aa, "check_patches", patch_scope["check_patches"]):
        composition_scope["check_composition"](
            779, 4 * ten(-256), F(21, 10) * ten(-128), far_patch, ten(230), 0
        )


if __name__ == "__main__":
    main()
