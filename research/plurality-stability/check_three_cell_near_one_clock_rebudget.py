
#!/usr/bin/env python3
"""Replay the clock rebudget and retained near-one comparison at e=10^-368."""
from fractions import Fraction as F
from inspect import getsource

import check_three_cell_near_one_local_mesoscopic_defect as ref

ten = ref.ten
revise_once = ref.revise_once
N = 368
D_UPPER = 4*ten(-134)
D_ROOT = F(201, 100)*ten(-67)
DELTA_SHARE = 500
WEIGHT_SHARE = 300
EXCESS_SHARE = F(11, 10)
MEAN_COEFFICIENT = F(130,100)*ten(94)
EXCESS_COEFFICIENT = F(144,100)*ten(94)
ROUNDING_SHARE = 5*ten(13)


def check_packing():
    """Retain the model guards through the weighted-clock estimate."""
    src, marker, _ = getsource(ref.check_second_packing).partition(
        "    assert 8*2*ten(98)+2400*ten(6) < 2*ten(99)"
    )
    if not marker:
        raise ValueError("The previous common-clock boundary changed")
    for old,new in (
        ("scale = ten(48)", "scale = 9*ten(45)"),
        ("assert scale**2 == ten(96)", "assert scale**2 == 81*ten(90)"),
        ("< 2*ten(98)", "< MEAN_COEFFICIENT"),
        ("seam = model_tolerance*(xi/256)/ten(8)",
         "seam = F(4,25)*model_tolerance*(xi/256)/700000"),
        ("assert 48*seam/((xi/256)/ten(6)) < model_tolerance",
         "assert 6*(1+seam)*seam/((xi/256)/700000) < model_tolerance"),
    ):
        src=revise_once(src,old,new)
    scope = vars(ref).copy()
    scope.update(N=N, MEAN_COEFFICIENT=MEAN_COEFFICIENT)
    seam=getsource(ref.check_seam)
    seam=revise_once(seam,"u = epsilon/ten(6)","u = epsilon/700000")
    seam=revise_once(seam,"w = lam*u/100","w = F(4,25)*lam*u")
    seam=revise_once(seam,"48*w/u < lam","6*(1+w)*w/u < lam")
    exec(compile(seam,"<integrated angular seam>","exec"),scope)
    exec(compile(src,"<inherited packing and blend means>","exec"),scope)
    scope["check_second_packing"]()

    e = ten(-N)
    assert 19**2 < N+1
    assert (160*81*ten(90)+10+40+8+200*5) < MEAN_COEFFICIENT
    assert F(5,DELTA_SHARE)+F(3,WEIGHT_SHARE)+1/EXCESS_SHARE < 1

    # d(A,T) <= 1e-8 by the retained unpriced entrance.
    assert ten(-8)<F(1,200)
    assert DELTA_SHARE*e < F(1,200)
    assert 10*DELTA_SHARE*e < F(1,16)
    assert 488<6*90
    translation_perimeter = 10*DELTA_SHARE*WEIGHT_SHARE*ten(6)
    assert translation_perimeter == F(15,10)*ten(12)
    assert EXCESS_SHARE*MEAN_COEFFICIENT+translation_perimeter < EXCESS_COEFFICIENT
    translation_mismatch = 32*10*DELTA_SHARE*WEIGHT_SHARE*ten(6)
    assert DELTA_SHARE+translation_mismatch < ROUNDING_SHARE

    slack=D_UPPER-ROUNDING_SHARE*e
    assert slack>0 and slack**2 > (
        ten(7)*EXCESS_COEFFICIENT*e*(1+ten(123)*D_UPPER)
    )
    assert D_UPPER < D_ROOT**2
    far=ten(-44)*(ref.aa.NORMAL_TARGET/10-4*ref.aa.NORMAL_ERROR)*(ref.FAR/20000)**2
    near=F(13,100)*(ref.aa.NORMAL_TARGET/10-4*ref.aa.NORMAL_ERROR)*(ref.NEAR/20000)**2
    assert D_UPPER < min(far,near)
    print("Rebudgeted common clocks give d < 4e-134 and sqrt(d) < 2.01e-67.")


def check_composed():
    """Replay the original annular and chart budgets at the new input."""
    src=getsource(ref.check_pinning)
    for old,new in (
        ("(ten(54))**2 * e <= mismatch**2",
         "F(144,100)*ten(101)*e*(1+ten(123)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ("(ten(54))**2 * e < root_mismatch**4", "mismatch < root_mismatch**2"),
        ("(ten(54))**2*e<mismatch**2",
         "F(144,100)*ten(101)*e*(1+ten(123)*mismatch)<(mismatch-5*ten(13)*e)**2"),
        ("return root_pin,target,2*A,H","return root_pin,target,2*A,H,price,pivot"),
        ("root_pin, target, total_annular, shell_height = scope",
         "root_pin, target, total_annular, shell_height, price, pivot = scope"),
        ("    assert root_pin < F(2,1000)*target",
         """    assert root_pin < 9*ten(-59)*target
    assert price < 4*ten(-63)*e and pivot < 5*ten(-64)
    assert total_annular < ten(-275)*target**2
    assert root_pin < F(2,1000)*target"""),
        ('Complete added noise range: 1e-389 < e <= 1e-375.',
         'Complete added noise range: 1e-375 < e <= 1e-368.'),
    ):
        src=revise_once(src,old,new)

    coarse=revise_once(getsource(ref.coarse_binary_support),
                       'residual = ten(-371)','residual = ten(-364)')
    scope=vars(ref).copy()
    scope.update(N=N,D_UPPER=D_UPPER,D_ROOT=D_ROOT)
    exec(compile(coarse,"<AF5 residual at the new noise>","exec"),scope)
    exec(compile(src,"<clock rebudget and composed comparison>","exec"),scope)
    scope["check_pinning"]()


def main():
    ref.check_entrance()
    check_packing()
    check_composed()


if __name__=="__main__":
    main()
