"""Replay directed parity reserves for the joint degree-two contact test."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_antipodal_centroid_reserve import (
    first_tail,
    rounded_first_weight_upper,
)
from check_three_cell_signed_contact_band import simplex_values


RATES_AND_RESERVES = (
    (800, 2000, 23387),
    (810, 4000, 67590),
    (820, 8000, 39700),
    (825, 16000, 22996),
    (827, 16000, 881),
    (828, 32000, 8574),
    (829, 64000, 7030),
    (830, 128000, 600),
)


def main():
    ctx.prec = 128
    radial_cap = arb(216369)/10**6
    top_one_third = 2*(arb(3)/2).log()/3
    top_two_thirds = arb(3).log()/3
    radial_bound = (
        top_one_third**2+(top_two_thirds-top_one_third)**2+top_two_thirds**2
    )
    if not radial_bound < radial_cap:
        raise ValueError("The (JR10) radial cap lies outside its reported enclosure")
    if not 9/(16*arb.pi()**2) < radial_cap:
        raise ValueError("The simplex degree-two weight does not give monotonicity")
    orientation = 2*first_tail(Fraction(1, 3))-first_tail(Fraction(1))
    if not orientation > 0:
        raise ValueError("The orientation margin is not positive")

    for numerator, denominator, printed_margin in RATES_AND_RESERVES:
        rate = Fraction(numerator, 1000)
        defect = Fraction(1, denominator)
        stability, slope, _ = simplex_values(rate)
        r = arb(rate.numerator)/rate.denominator
        floor = 3*(stability-arb(1)/3)-r*slope
        upper = (2*r*rounded_first_weight_upper(defect)
                 +r**2*(radial_cap+arb(1)/denominator))
        margin = floor-upper
        if not margin > arb(printed_margin)/10**7:
            raise ValueError(f"The joint-head reserve failed at {rate}")
        print(rate, defect, "margin", margin)

    rate = Fraction(22, 25)
    stability, slope, _ = simplex_values(rate)
    r = arb(rate.numerator)/rate.denominator
    floor = 3*(stability-arb(1)/3)-r*slope
    first = 2*(first_tail(Fraction(2, 3))/arb.pi())**2
    second = 2*(arb(3)/2).log()**2/3
    excess = 2*r*first+r**2*second-floor
    if not excess > 0:
        raise ValueError("The disk-and-halfplanes head does not pass the test")
    print(rate, "disk-and-halfplanes head excess", excess)


if __name__ == "__main__":
    main()
