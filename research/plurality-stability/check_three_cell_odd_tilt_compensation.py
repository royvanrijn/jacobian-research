"""Directed compensation of the seventh and ninth quartic Taylor terms."""

import argparse
from fractions import Fraction
import json
from math import comb
from pathlib import Path

from flint import arb, ctx


RECEIPT = Path(__file__).with_name("three_cell_odd_tilt_compensation_verification.json")
PANELS = 2048
ODD = ((1, Fraction(0)), (3, Fraction(0)), (5, Fraction(0)),
       (7, Fraction(1, 20)), (9, Fraction(9, 100)))
CONTRIBUTIONS = ((7, Fraction(1, 8)), (9, Fraction(1, 4)))


def ball(ref):
    return arb(ref.numerator)/ref.denominator


def cosine_coefficient(order, frequency):
    return Fraction(comb(order, (order-frequency)//2), 2**(order-1))


def slack(order, epsilon):
    pi = arb.pi()
    coefficients = tuple((m, ball(cosine_coefficient(order, m))/m**2)
                         for m in range(1, order+1, 2))
    endpoint = 2*sum(w for _, w in coefficients)
    error = ball(epsilon)

    def evaluate(u):
        value = sum(w*(1-(m*u).cos_pi()) for m, w in coefficients)
        return value-endpoint*u**2*(2-u**2)+error*u.sin_pi()**2

    def second(u):
        return pi**2*(u.cos_pi()**order+2*error*(2*u).cos_pi())+(12*u**2-4)*endpoint

    return evaluate, second, (pi**2*(1+2*error)+8*endpoint).upper()


def check_odd(order, error):
    value, second, curvature = slack(order, error)
    start, stop = arb(1)/128, 1-arb(1)/128
    left_curvature = second(arb(0).union(start))
    right_curvature = second(stop.union(arb(1)))
    if not (left_curvature > 0 and right_curvature > 0):
        raise ValueError(f"Unverified convexity near an endpoint for degree {order}")
    # The value and first derivative vanish at both endpoints.
    width = (stop-start)/PANELS
    interior_margin = (min(value(start+i*width).lower() for i in range(PANELS+1))
                       -curvature*width**2/8).lower()
    if not interior_margin > 0:
        raise ValueError(f"Unverified interior margin for degree {order}")
    return {"order": order, "deficit_coefficient": str(error),
            "left_curvature_lower": str(left_curvature.lower()),
            "right_curvature_lower": str(right_curvature.lower()),
            "interior_margin": str(interior_margin)}


def calculate():
    ctx.prec = 100
    odd = [check_odd(j, error) for j,error in ODD]
    spending = {6: Fraction(0), 8: Fraction(0), 10: Fraction(0)}
    margins = []
    for order, share in CONTRIBUTIONS:
        low, high = (cosine_coefficient(even, 2)/2 for even in (order-1, order+1))
        margin = 4*share**2*Fraction(order, order+1)*low*high-dict(ODD)[order]**2
        if margin <= 0:
            raise ValueError("The adjacent even degrees cannot cover the odd deficit")
        margins.append(str(margin))
        for even in (order-1, order+1):
            spending[even] += share
    if max(spending.values()) > 1:
        raise ValueError("Even terms were spent more than once")
    counterexamples = []
    for order in (7, 9):
        value, _, _ = slack(order, Fraction(0))
        violation = value(arb(4)/5)
        if not violation < 0:
            raise ValueError("The uncompensated comparison was expected to fail")
        counterexamples.append(str(violation.upper()))
    return {"arb_precision_bits": ctx.prec, "interior_panels": PANELS,
            "odd_bounds": odd, "adjacent_squared_margins": margins,
            "even_spending": {str(even): str(share) for even, share in spending.items()},
            "uncompensated_upper_at_four_fifths": counterexamples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    args = parser.parse_args()
    observed = calculate()
    if args.verify and observed != json.loads(args.verify.read_text()):
        raise ValueError("The compensated Taylor comparison differs from the receipt")
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
