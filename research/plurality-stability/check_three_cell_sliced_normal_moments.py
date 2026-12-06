#!/usr/bin/env python3
"""Replay the rational margins in the sliced normal-moment exclusions."""
from fractions import Fraction as Q


def main():
    rl, ru = Q(223,250), Q(118,125)
    pi_up = Q(22,7)
    assert Q(9,12)-Q(9,2)/pi_up**2 < Q(3,10)
    rayleigh = pi_up**2/9-Q(1,2)+Q(9,16)+Q(3,40)
    assert Q(2,1)/(1+rl**2) < Q(17,16)**2
    z = 1-(1-rl)*rayleigh-4*Q(17,16)*Q(1,100)
    assert z > Q(41,50)
    assert Q(17,16)/(Q(41,50)*Q(3,2)*22) < Q(1,24)
    beta_max = (1-rl)/(2*(1+rl))
    assert beta_max == Q(27,946)
    gain_ratio = Q(3,2)*(1-beta_max)*Q(41,50)*(1-ru/6)
    assert gain_ratio > Q(10068,10000)
    assert Q(1,320)/Q(5,8) == Q(1,200)
    example = 3*(Q(7,100)**2/12+Q(1,200)**2+Q(2,25)*Q(3,25)**2)
    assert example < (1-ru**2)/22
    print("Sliced normal-moment margins passed in rational arithmetic.")


if __name__ == "__main__":
    main()
