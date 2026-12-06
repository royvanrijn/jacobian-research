#!/usr/bin/env python3
"""Check binary product-pinning constants."""
from fractions import Fraction as Q
from math import factorial


def exp_upper(v):
    assert 0 < v < 1
    return sum(v**k/factorial(k) for k in range(7)) + v**7/factorial(7)/(1-v/8)


def main():
    pi_lo, pi_hi = Q(157,50), Q(22,7)
    assert 25/(2*pi_hi) > exp_upper(Q(1,2))**2  # phi(1) > 1/5
    assert 160 < 13**2
    assert Q(1,10)*Q(1,4) == Q(1,40)
    assert 40*13**2 == 6760
    assert 144*3380 == 486720
    assert Q(486720,2)+5 < 250000

    epsilon = Q(4,10**7)
    weighted_coeff = (1-2*epsilon)/2-250000*(2*epsilon+63*epsilon**2)
    assert weighted_coeff > Q(1,4)
    assert Q(1,4)/250000 == Q(1,10**6)
    assert 8/pi_lo < 3
    assert 250000*Q(1,2*10**6) == Q(1,8)
    assert Q(1,8)/250000 == Q(1,2*10**6)
    assert 3*Q(1,4000)**2 < Q(1,2*10**6)

    assert Q(1,4)*2*Q(1,8)*Q(1,5)==Q(1,80)
    assert Q(1,80)*Q(1,16)==Q(1,1280)
    assert 2*Q(1,1280)*Q(1,4)==Q(1,2560)
    print("Ordinary binary product-pinning margins passed in rational arithmetic.")


if __name__ == "__main__":
    main()
