#!/usr/bin/env python3
"""Replay the refined actual-winner phase density constants."""
from fractions import Fraction as F
from flint import arb, ctx



def main():
    ctx.prec = 100
    pi = arb.pi()
    exp_moment = (arb(1)/200).exp()
    weighted_radial_length = exp_moment * (pi/2).sqrt() / (arb(99)/100)**(arb(3)/2)
    weighted_first_normal = exp_moment / ((2*pi).sqrt() * (arb(99)/100)**(arb(3)/2))
    weighted_second_radial = 2*exp_moment/(arb(99)/100)**2
    assert arb(101)/100 * weighted_radial_length < arb(13)/10
    assert (arb(1)/4-(-arb(9)/2).exp())*2*pi*arb(99)/100 > 1
    assert (F(83,100)-F(1,3600))/(3*2*F(13,10)) > F(1,10)

    radius_min = 1000
    assert arb(101)/100 * weighted_second_radial < arb(21)/10
    assert arb(101)/100 * (weighted_first_normal + 2*weighted_second_radial/radius_min) < arb(42)/100
    assert arb(101)/100 * 4*weighted_second_radial/radius_min < arb(42)/100
    assert arb(21)/10 * pi.sqrt()/radius_min < arb(1)/250

    disk_lower = (
        (arb(99)/100) * (2/pi.sqrt()) * (1-arb(25)/(4*14**2)).sqrt()
        * ((pi/2).sqrt() - (arb(26)/5)*(-arb(25)/2).exp())
    )
    assert (arb(radius_min)/2)**2/400 > pi*14**2
    assert disk_lower > arb(137)/100
    assert (F(137,100)-F(1,3600))/3 > F(455,1000)
    assert (F(137,100)-F(1,3600)-F(4,1000))/2 > F(681,1000)
    assert F(455,1000)/(4*F(42,100)) > F(27,100)
    assert F(681,1000)/(4*F(42,100)) > F(81,200)

    for coefficient, target in ((F(27,100), F(1,20)), (F(81,200), F(1,8))):
        q = arb(1)/400
        multiplier = arb(coefficient.numerator)/coefficient.denominator
        for _ in range(4):
            q = multiplier*q.sqrt()
        assert q > arb(target.numerator)/target.denominator
        print("Four-doubling density lower formula", q)


if __name__ == "__main__":
    main()
