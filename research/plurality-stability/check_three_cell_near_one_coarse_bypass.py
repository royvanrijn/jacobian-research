#!/usr/bin/env python3
"""Replay unconditional density, first entrance and improved weighted packing."""
from fractions import Fraction as F
from math import factorial

from check_three_cell_near_one_density_packing import check_density

PI_UPPER = F(22, 7)
DENSITY = F(1, 16384)
K = 2053
ALPHA = F(1, 100)


def ten(power):
    return F(10)**power


def check_unpriced_density():
    """The DP2 recurrence with uniform volume-repair price and radius guards."""
    check_density()
    # UR2 bound for a unit parameter, divided by twice the volume inverse.
    price_over_e = 4*3*ten(6)*ten(10)/2
    assert price_over_e == 6*ten(16)
    assert F(1, 3)-price_over_e*ten(-33) > F(1, 4)
    assert PI_UPPER < 4
    # 2e19*e*min(1,sqrt(V)) is controlled in both V regimes.
    assert 2*ten(19)*ten(-33) < F(1, 3600)
    assert 2*ten(19)*ten(-23) < F(1, 3600)


def check_model_fit(n_min, n_max, xi, scale, length, coefficient, density_cap):
    """The same DP3 score-packing geometry for either coarse entrance."""
    e = ten(-n_min)
    model_tolerance = (xi/256)**2/(2*ten(20))
    seam = model_tolerance**2/ten(8)
    trace = model_tolerance/ten(11)
    delta = 1/(16*scale)
    assert xi < DENSITY*ALPHA**2
    assert model_tolerance < ten(-40)
    assert delta <= trace/100
    exponent = seam**2/(2*delta**2)
    assert 4*PI_UPPER*K**2*factorial(100)/(delta*exponent**100) < model_tolerance
    assert (48**2)*K*seam < model_tolerance**2

    M, L = 10*(n_max+1), 4*(n_max+1)
    assert 16*length*(coefficient+67*(M+3))*K**2 < model_tolerance
    assert 16*length*K*(M+4) < ten(-17)
    assert 16*length*K < ten(-22)
    assert e*(M+4) < ten(-33)

    a, witness = e*scale, e*L
    assert L/ALPHA < scale
    assert 4 <= ALPHA*scale
    assert a+witness < length/100
    assert witness+length/32 < length/16
    assert (M+4)*length/32 < density_cap
    assert (M+4)*ALPHA*length < density_cap
    assert (M+4)*length/16 < F(1, 100)
    assert length/32 > 4*e
    assert 8*ALPHA < 1

    # Tail comparisons for every L(n)=4(n+1), M(n)=10(n+1).
    lower = sum(F(7,3)**j/factorial(j) for j in range(9))
    assert lower > 10
    assert 8*(n_min+1) > 4*F(7,3)
    assert 50*(n_min+1) > 3*F(7,3)
    assert PI_UPPER*2*32**2/DENSITY < ten(9)


def check_entrance(n_min=368, n_max=530):
    """A first coarse localization without using a simplex-price chart."""
    check_unpriced_density()
    e = ten(-n_min)
    check_model_fit(n_min, n_max, ten(-9), ten(95), ten(-71),
                    7*ten(19), ten(-23))
    assert 4*ten(190)*(1+ten(151)) < 8*ten(341)
    # e^4, e^2 and the weighted tail after dividing by e are harmless.
    assert 40*8*ten(341)+10+40+8 < ten(344)
    assert 60*e < F(1, 2)
    assert 2*(ten(344)+60) < 3*ten(344)
    assert 34**2*10 < 108**2
    assert n_min % 2 == 0
    perimeter_error = 3*ten(344)*e+108*ten(-n_min//2)
    assert 20*e < ten(-8)
    assert ten(7)*perimeter_error < (ten(-8)-20*e)**2
    print(f"Unpriced coarse entrance holds for noise decades [{n_min},{n_max}].")


def check_weighted_packing(n_min=488, n_max=530):
    """Sharper second localization, now using the established coarse entrance."""
    check_model_fit(n_min, n_max, 6*ten(-9), ten(92), ten(-63),
                    456*ten(8), ten(-14))
    e = ten(-n_min)
    assert ten(9)/ten(-63)**2 == ten(135)
    assert 40*4*ten(184)+10+40+8+200*5 < ten(187)
    assert ten(187)*e*(1+ten(135)*ten(-8)) < F(1, 2)

    # Bound W(4sqrt(n+1)) in the common clock comparison.
    assert F(n_min+1, 16) <= (F(23, 10)*n_min/200)**2
    assert sum(F(23,10)**j/factorial(j) for j in range(21)) + (
        F(23,10)**21/(factorial(21)*(1-F(23,10)/22))
    ) < 10
    assert (25*(n_min+1))**100 < ten(n_min)
    assert F(n_min+2,n_min+1)**100 < 10
    assert F(160,3)*ten(-(n_min+1)) < 1
    assert n_max <= 600
    assert 8*ten(187)+2400*ten(6) < ten(188)
    assert ten(195) < (ten(98)-ten(5))**2
    assert 2*98+135 == 331
    print(f"Improved weighted blend packing holds for noise decades [{n_min},{n_max}].")


def main():
    check_entrance()
    check_weighted_packing()


if __name__ == "__main__":
    main()
