#!/usr/bin/env python3
"""Replay the affine binary seed and shortened near-one launch."""
from fractions import Fraction as F
from inspect import getsource
from math import factorial
from unittest.mock import patch

import check_three_cell_near_one_through_crossings as early

ts = early.ts
aa = ts.aa
tw = early.tw
na = early.na
revise_once = early.revise_once
ten = early.ten


def coarse_binary_support(e):
    """Bound the coarse SC1 window and its accurately calibrated seed."""
    affine_radius = ten(61)
    slope = ten(-3)
    half_cut = ten(4)
    parameter = 100 * (4 * affine_radius + 1)
    support = ten(137) * parameter**4 / slope**4
    directed_support = 3 * ten(403)
    assert support < directed_support
    assert e < 1 / directed_support
    assert e * ten(25) * 101 * (parameter + 1)**2 < 1

    derivative_residual = ten(-646)
    tail = (affine_radius + 1) * factorial(6) / (affine_radius**2 / 2)**6
    height = 2 * affine_radius * slope
    forcing = 2 * (50 * e + e**2 * (affine_radius + height / 2 + F(3, 4)) + tail)
    assert forcing < derivative_residual

    energy_root = 4 * ten(-34)
    assert F(4, 5) * slope**2 / affine_radius + 8 * derivative_residual * slope * affine_radius < energy_root**2
    assert 21 * 101**2 * 8 < 1310**2
    fitted_slope = 3 * ten(-30)
    assert 2 * (3 * derivative_residual + 1310 * energy_root + 4 * slope * ten(-100)) + 1310 * energy_root < fitted_slope
    height_in_seed = (1 + fitted_slope**2) * 20 * (1 + 16 * half_cut**2) * energy_root + 3 * half_cut * fitted_slope
    assert height_in_seed < F(13, 10) * ten(-23)
    assert 6 * half_cut * height_in_seed < ten(-18) < 18 * ten(-27) * half_cut**2
    assert 2 * slope < F(1, 100)
    assert 1 - 6 * slope - 10 * F(1, 100) > F(1, 2)
    assert F(1, 10) - 4 * F(1, 100) > F(1, 20)
    return directed_support


def build_function(module, name, edits, extra_globals=None):
    """Install exact source changes in a private replay namespace."""
    source = getsource(getattr(module, name))
    for old, new in edits:
        source = revise_once(source, old, new)
    namespace = vars(module).copy()
    if extra_globals is not None:
        namespace.update(extra_globals)
    exec(compile(source, f"<modified {name}>", "exec"), namespace)
    return namespace[name]


def main():
    e = ten(-650)
    near_patch = ten(-81)
    far_patch = 3 * ten(-58)
    mismatch = F(11, 10) * ten(-186)
    support = coarse_binary_support(e)
    early.check_physical_densities(near_patch, far_patch)
    comparison = early.check_earlier_cutoff()

    # Retain the strength of the near fitted window with the actual CF2
    # price. Verify its altered ternary tolerance and deepest binary join.
    assert 6 * ten(-20) * F(22, 7) + F(15, 100) * F(22, 7)**2 / (2 + 100)**2 < 1
    assert ten(-22) < 9 * ten(-13) * (2 * ten(-5))**2
    assert F(1, 10240) - (2 + F(1, 1024)) * 2 * ten(-5) > F(1, 20000)
    assert 4 * 2 * ten(-5) < 1

    patch_check = build_function(
        aa, "check_patches",
        [("ten(-128)", "ten(-44)"), ("ten(-2)), (FAR_PATCH", "F(13,100)), (FAR_PATCH")],
        {"NEAR_PATCH": near_patch, "FAR_PATCH": far_patch},
    )

    coarse_start = getsource(aa.check_coarse_start)
    for old, new in (
        ("fit_error = ten(-74)", "fit_error = ten(-62)"),
        ("mesh = ten(-210)", "mesh = ten(-177)"),
        ("mass_error_root_upper = ten(-34)", "mass_error_root_upper = ten(-29)"),
    ):
        coarse_start = revise_once(coarse_start, old, new)
    assert coarse_start.count("ten(-37)") == 2
    coarse_start = coarse_start.replace("ten(-37)", "ten(-31)")
    coarse_scope = vars(aa).copy()
    exec(compile(coarse_start, "<coarse entrance with larger fit error>", "exec"), coarse_scope)

    packing_check = build_function(
        aa, "check_sharp_packing",
        [
            ("(5 * (n_min + 1))**200", "(25 * (n_min + 1))**100"),
            ("F(n_min + 2, n_min + 1)**200", "F(n_min + 2, n_min + 1)**100"),
            ("assert ten(331)**2 * e < 1",
             "assert 2*ten(133)*ten(-325)+ten(464)*e < F(11,10)*ten(-186)"),
        ],
    )

    memo = """    for old,new in (
        ("456 * 10**8 + 67 * 101","1 + 67 * 101"),
        ("ten(-23) / 256","ten(-22) / 256")
    ):
        assert old in routine
        routine=routine.replace(old,new)
    routine+="    return pivot,price\\n" """
    composition = getsource(ts.check_composition)
    for old, new in (
        ("R=F(401,100)*ten(469)", "R=F(401,100)*ten(411)"),
        ('    routine+="    return pivot,price\\n"', memo.rstrip()),
        (tw.OLD_WEIGHT, na.QUADRATIC_TANGENTIAL_WEIGHT),
        ("root_E_loc=ten(-300)", "root_E_loc=ten(-320)"),
        (tw.OLD_PINNING, na.PRICE_ADJUSTED_PINNING.replace("ten(707)", "ten(620)")),
        (early.OLD_HEIGHT, early.CROSSING_FIT_HEIGHT),
        ("E=200*slope**2/R+slope*(e*R+R**2*q)",
         "E=200*slope**2/R+slope*(3*e*(pivot+2*e*R)*R+4*R**2*q)"),
        ("A=24*H**2/taper+48*lam*H*(taper+2*D)",
         "K=2*((nu+2*eta*(H+D))**2+2*eta)\n"
         "    A=24*H**2/taper+30*nu*H*(taper+2*D)+36*K*(H+D)**2*(taper+2*D)"),
    ):
        composition = revise_once(composition, old, new)
    composition += "\n    return root_pin,target,2*A,H\n"
    scope = vars(ts).copy()
    exec(compile(composition, "<shorter observation chart>", "exec"), scope)

    def substituted_support(user_width, user_slope):
        assert (user_width, user_slope) in (
            (10 * aa.BINARY_SCALE, 2 * aa.CHART_SEED),
            (4 * aa.BINARY_SCALE, 2 * ten(-27)),
        )
        return support

    with patch.multiple(
        aa,
        check_patches=patch_check,
        check_sharp_packing=packing_check,
        check_coarse_start=coarse_scope["check_coarse_start"],
        NEAR_PATCH=near_patch,
        CHART_SCALE=ten(405),
        ARM=ten(410),
        OBSERVATION_RADIUS=ten(411),
        collar_support=substituted_support,
    ):
        root_pin, target, total_annular, shell_height = scope["check_composition"](
            650, mismatch, 2 * ten(-93), far_patch, ten(8), 0
        )
    assert root_pin < ten(-27) * target
    assert total_annular < ten(-450) * target**2
    assert shell_height < ten(-295)
    print("Coarse SC1 graph support < 3e403, calibrated tie defect < 1e-18.")
    print("Chart observation radius = 1e411 and launch radius = 4.01e411.")
    print("Core/exterior relative coefficients:", comparison["relative_core_lower"],
          comparison["relative_exterior_lower"])


if __name__ == "__main__":
    main()
