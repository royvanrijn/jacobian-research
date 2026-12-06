#!/usr/bin/env python3
"""Check the rational margins in the projected interface-count estimates."""

from fractions import Fraction as Q


def exp_lower(v):
    assert 0 < v < 1
    return 1-v+v*v/2-v*v*v/6


def main():
    pi_lo, pi_hi = Q(314,100), Q(22,7)
    assert 2/pi_lo < Q(4,5)**2
    v = Q(9,125)+Q(9,38)
    assert exp_lower(v) > Q(7339,10000)
    assert Q(19,20)**2 > Q(9,10)
    factor90 = Q(3,2)*Q(20,19)*Q(7339,10000)
    assert factor90*Q(9,10) > 1
    assert 2*Q(20,19)*Q(7339,10000)*Q(11,15) > 1
    assert factor90*Q(134,155) > 1

    v = Q(8,100)*Q(95,100)+Q(9,78)
    assert exp_lower(v) > Q(8257,10000)
    assert Q(39,40)**2 > Q(95,100)
    assert Q(3,2)*Q(40,39)*Q(8257,10000)*Q(78,99) > 1

    dirichlet = Q(1,20)*(pi_hi**2/Q(5,2)**2-Q(1,2)+Q(9,4))
    slope = Q(1,20)**2*(1+Q(9,39))/2
    assert dirichlet+slope < Q(17,100)
    assert dirichlet+6*slope < Q(18,100)
    assert (1-Q(1,312))*(Q(83,100)+exp_lower(Q(3,5))*Q(82,100)/2) > 1

    assert Q(25,2)*(1+Q(1,289))*Q(1,10)**2/Q(9,10) < Q(14,100)
    assert 18*(1+Q(1,289))*Q(1,20)**2/Q(19,20) < Q(48,1000)
    assert Q(3,2)*Q(20,19)*Q(86,100)*(1-Q(4,25)-Q(50,867)-Q(2,32))/(1-Q(1,32)) > 1
    assert Q(3,2)*Q(40,39)*Q(952,1000)*(1-Q(4,25)-Q(86,867)-Q(2,25))/(1-Q(1,25)) > 1
    print("Projected interface-count margins passed in rational arithmetic.")


if __name__ == "__main__":
    main()
