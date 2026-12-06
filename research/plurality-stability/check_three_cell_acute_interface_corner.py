#!/usr/bin/env python3
"""Check the directed elementary constants for the acute-corner comparison."""
from fractions import Fraction as Q
from math import factorial


def main():
    pi_lo, pi_hi = Q(157,50), Q(22,7)
    assert Q(1733,1000)**2 > 3
    assert Q(1773,1000)**2 > pi_hi
    assert sum(Q(4)**n/factorial(n) for n in range(13)) > 1/Q(184,10000)
    gain_lower = 4*pi_lo/(3*Q(1733,1000))-1-Q(1773,1000)*Q(184,10000)
    assert gain_lower > Q(138,100)
    assert 1-(pi_hi/10)**2/2 > Q(95,100)
    assert Q(2508,1000)**2 > 2*pi_hi
    assert Q(2508,1000)*pi_hi**2/80 < Q(311,1000)
    assert 2*Q(95,100)**2*Q(138,100)> 2+Q(311,1000)
    assert (1-Q(1,20)**2/2)**2*(1-Q(19,20)**2/2)>Q(1,2)
    print("Acute interface corner margins passed in rational arithmetic.")


if __name__ == "__main__":
    main()
