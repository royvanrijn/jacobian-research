#!/usr/bin/env python3
"""Replay the relative midpoint-curvature bound and its pinning budgets."""

from fractions import Fraction as F
from textwrap import dedent
from unittest.mock import patch

import check_three_cell_near_one_short_launch_191 as launch191

ten = launch191.ten
annulus = launch191.base.na
CURVATURE = 11 * ten(7)
APEX_CHARGE = 8 * ten(12)


def check_constants():
    # Upgraded left-pinned L² chain and each fiber estimate.
    chain = 8 * 9**2
    center_energy = 90 * chain
    width_energy = 33 * chain
    absolute_sorting = 180000
    centroid_constant = 3 * (
        20 * absolute_sorting + 4 * (center_energy + width_energy)
    )
    assert centroid_constant < 12 * ten(6)
    assert F(7, 4)**2 > 3
    assert 5 * F(7, 4) * 12 * ten(6) + 12 * width_energy < CURVATURE

    # Uniform bounds on the calibration derivative; c = 2/3.
    c_sqrt3 = F(2, 3) * F(7, 4)
    assert F(7, 4) > F(3, 2)
    assert F(2, 3)**2 * 3 * F(5, 2)**2 < 5**2
    assert c_sqrt3 * F(4, 3) * F(5, 4) < 4
    assert F(2, 3) * F(5, 2) < 4
    assert F(2, 3) / 2 < 1

    # The worst tangential clipping error is at most 4η(2L+1)m times
    # the Gaussian cutoff tail. Here L≥1 and η L²≤1/10.
    assert 4 * 3 * F(1, 10) < 2

    # The actual triple remains in the pinned core. DP2 and QJ13
    # bound the excess apex shift when its noise-coordinate distance
    # is at least 16.
    assert F(5, 4)**2 * 14 * ten(6) < 4680**2
    assert 4680 * 16 * 16384 < 13 * ten(8)
    assert 8 * ten(6) < 2830**2
    assert 2 * F(100, 99) * 13 * ten(8) * 2830 < APEX_CHARGE


RELATIVE_WEIGHT = """    midpoint_radius=Q+D/2
    affine=nu*midpoint_radius
    radial=eta*midpoint_radius**2
    assert affine+radial<F(1,10)
    assert F(2,3)*F(1,10)+F(1,2)*F(1,10)**2<F(1,12)
    assert 2*F(1,2)**2/F(99,100)<2
    remaining_drift=2*F(100,99)*e*(pivot+16*e)
    slope_sum=remaining_drift+3*nu**2*midpoint_radius
    slope_sum+=8*eta*nu*midpoint_radius**2+F(16,3)*eta**2*midpoint_radius**3
    weighted_error=slope_sum+2*(affine+radial)**3+10*q"""

RELATIVE_PINNING = """    mass_prefactor=F(97,100)*ten(707)
    assert 8*ten(6)*Q**3<mass_prefactor**2
    assert F(5,4)*R/1000<Q and R/800<R/5
    assert 4*e*R/4000<ten(-23) and 4*e<ten(-33)
    absorption=(11*ten(7)*eta+8*ten(12)*e**2)*Q**2
    absorption+=2*ten(30)*e**3*mass_prefactor**2
    assert absorption<F(1,4)
    assert price<e and e*(1+pivot+e*R/8)<ten(-6)
    root_pin=2*mass_prefactor*(6*price+weighted_error+8*q)
    target=51*ten(-54)
    assert 1460*ten(16)*target<ten(-33)
    assert root_pin<target/2
    assert 2*A<(target/2)**2"""


def check_isolated_larger_noise():
    """Only the isolated pinning inequality with the chart inputs fixed."""
    e = ten(-188)
    pivot = ten(31) * ten(-94)
    price = 2 * ten(56) * e**2
    R = launch191.LAUNCH
    Q = F(21, 80) * R
    D = F(1000)
    q = ten(-166666)
    nu = F(100, 99) * e * (pivot + e * R / 8)
    eta = e**2
    p = F(14, 10) * ten(197)
    scope = dict(F=F, e=e, pivot=pivot, R=R, nu=nu, Q=Q, D=D, eta=eta, q=q)
    exec(compile(dedent(RELATIVE_WEIGHT), "<relative curvature>", "exec"), scope)
    assert 8 * ten(6) * Q**3 < p**2
    assert (CURVATURE * eta + APEX_CHARGE * e**2) * Q**2 + 2 * ten(30) * e**3 * p**2 < F(1, 4)
    target = 51 * ten(-54)
    proposed = 2 * p * (6 * price + scope["weighted_error"] + 8 * q)
    old = 2 * p * (2 * nu + 4 * eta * scope["midpoint_radius"])
    assert proposed < F(12, 100) * target < target / 2
    assert old > 3000 * target
    print("Fixed launch at e=1e-188: curvature and repair absorb, new linear ratio < .12, old > 3000.")
    print("This isolated arithmetic uses chart and pressure inputs from the prior architecture.")


def main():
    check_constants()
    with patch.multiple(annulus, QUADRATIC_TANGENTIAL_WEIGHT=RELATIVE_WEIGHT,
                        PRICE_ADJUSTED_PINNING=RELATIVE_PINNING):
        launch191.main()
    check_isolated_larger_noise()


if __name__ == "__main__":
    main()
