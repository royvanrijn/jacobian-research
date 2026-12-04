#!/usr/bin/env python3
"""Directed phase-density constant and exact weighted packing scales."""
from fractions import Fraction as F
from math import factorial

from flint import arb, ctx


def ten(power):
    return F(10)**power


DENSITY = F(1,16384)
PI_UPPER = F(22,7)


def check_density():
    ctx.prec = max(ctx.prec, 100)
    disk_cut = arb(99)/100*(1-(-arb(25)/2).exp()-1/(2*arb.pi()))
    assert disk_cut > arb(83)/100
    assert (F(83,100)-F(1,3600))/3 > F(1,4)
    exponent = 2*(ten(-14)+F(5,2)*ten(-33)+ten(-28))
    assert exponent < ten(-12)
    assert 2*ten(10)*ten(-33) < F(1,3600)
    assert 2*ten(10)*ten(-14) < F(1,3600)
    # The second bound uses sqrt(pi)/(M+2) < 1.
    assert PI_UPPER < 4
    assert F(1,8)/32**2 > DENSITY
    assert F(1,256)/64 == DENSITY
    assert F(1,512)*128 <= 1
    assert F(1,32*512) == DENSITY
    assert F(64,256) == F(1,4)
    assert DENSITY == F(1,128)**2
    return disk_cut


def check_packing(n_min=580, n_max=687):
    """Check DP1–DP3 for all integer noise decades in the range."""
    disk_cut = check_density()
    assert 580 <= n_min <= n_max <= 687
    eps = ten(-n_min)
    model_radius = 2053
    fit_error = ten(-9)/256
    tolerance = fit_error**2/(2*ten(20))
    seam = tolerance**2/ten(8)
    trace = tolerance/ten(11)
    assert ten(-9) < DENSITY/100**2
    assert tolerance < ten(-40)
    delta = 1/(16*ten(95))
    assert delta <= trace/100
    exponent = seam**2/(2*delta**2)
    assert 4*PI_UPPER*model_radius**2*factorial(100)/(delta*exponent**100) < tolerance
    assert (48**2)*model_radius*seam < tolerance**2

    smallest_center = 10*(n_min+1)
    largest_center = 10*(n_max+1)
    smallest_length = ten(-70)/(largest_center+4)
    largest_length = ten(-70)/(smallest_center+4)
    transfer_bound = 16*largest_length*(456*10**8+67*(largest_center+3))*model_radius**2
    assert transfer_bound < tolerance
    assert 16*largest_length*model_radius*(largest_center+4) < ten(-12)
    assert eps*(largest_center+4) < ten(-33)
    assert smallest_length > ten(-74)
    largest_blend_disk = eps*ten(95)
    largest_witness_radius = 4*(n_max+1)*eps
    assert 4*100*(n_max+1) < ten(95)
    assert largest_blend_disk+largest_witness_radius < smallest_length/100
    assert largest_witness_radius+smallest_length/32 < smallest_length/16
    assert (largest_center+2)*largest_length/32 < ten(-14)
    assert smallest_length/32 > 4*eps
    assert 4*eps < largest_blend_disk/100
    assert PI_UPPER*(2*32**2/DENSITY) < ten(9)
    assert ten(9)/smallest_length**2 < ten(157)
    assert 40*4*ten(190)+10+40+8+200*5 < ten(193)
    assert ten(193)*eps*(1+ten(157)*ten(-8)) < F(1,2)
    assert 24**2 <= n_min+1
    assert F(n_min+1,96) <= F(23,10)*n_min/200
    assert sum(F(23,10)**j/factorial(j) for j in range(21)) + (
        F(23,10)**21/(factorial(21)*(1-F(23,10)/22))
    ) < 10
    assert (25*(n_min+1))**100 < ten(n_min)
    assert F(n_min+2,n_min+1)**100 < 10
    assert F(160,3)*ten(-(n_min+1)) < 1
    assert 8*ten(193)+2400*ten(7) < ten(194)
    assert ten(201) < (ten(101)-ten(5))**2
    assert 2*101+157 == 359
    print("Disk cut coefficient > .83:", disk_cut.lower())
    print(f"DP1–DP3 pass for noise decades [{n_min},{n_max}].")


if __name__ == "__main__":
    check_packing()
