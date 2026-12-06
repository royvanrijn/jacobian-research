#!/usr/bin/env python3
"""Replay the numerical guards in the short-interface curvature test."""
from fractions import Fraction as Q
from math import factorial


def exp_upper(v):
    assert 0 < v < 1
    return sum(v**k/factorial(k) for k in range(7)) + v**7/factorial(7)/(1-v/8)


def exp_negative_upper(v):
    assert 0 < v < 1
    return sum((-v)**k/factorial(k) for k in range(7))


def main():
    rl, ru, pi_lo = Q(223,250), Q(118,125), Q(157,50)
    beta_max = (1-rl)/(2*(1+rl))
    cutoff = Q(17,20)**2
    assert 1/2 < cutoff
    assert 2*exp_upper(2*cutoff-1) < pi_lo
    assert Q(25,48)*rl + 9*beta_max < cutoff

    smooth_exponent = Q(4,3)*Q(57,100)**2
    assert smooth_exponent < Q(1,2)
    assert Q(64,9)*exp_negative_upper(1-2*smooth_exponent) < 2*pi_lo

    lens_exponent = beta_max + 4*ru/81
    assert lens_exponent < Q(1,2)
    assert 16*ru**2*exp_negative_upper(1-2*lens_exponent) < 2*pi_lo
    assert sum(Q(1849,800)**k/factorial(k) for k in range(10)) > 10
    assert exp_upper(Q(2,25))/8 + Q(1,10) < Q(1,4)
    assert Q(17,20)**2*(1-rl**2)/2 < Q(2,25)
    assert 2/pi_lo < Q(4,5)**2
    assert 2*pi_lo*Q(243,1000)**2*sum(Q(1)/factorial(k) for k in range(8)) > 1
    assert Q(17,20)*ru*Q(4,5)+4*ru**2*Q(243,1000)*Q(17,20)**2 < Q(127,100)
    assert 128 > 9*Q(22,7)**2*Q(127,100)
    print("Short-interface curvature margins passed in rational arithmetic.")


if __name__ == "__main__":
    main()
