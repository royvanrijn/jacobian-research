"""Directed evaluation of the antipodal radial-even first-moment cuts."""
from fractions import Fraction

from flint import arb, ctx


def ball(value):
    return arb(value.numerator)/value.denominator


def first_tail(probability):
    if probability == 0:
        return arb(0)
    p = ball(probability)
    z = (-p.log()).sqrt()
    return p*arb(2).sqrt()*z+(arb.pi()/2).sqrt()*z.erfc()


def simplex_first_floor(rate):
    r = ball(rate)
    a, b = (-r).acos(), (r/2).acos()
    factor = 3/(2*arb.pi()**2)
    stability_centered = factor*(a*a-b*b)/2
    slope = factor*(a/(1-r*r).sqrt()+b/(2*(1-r*r/4).sqrt()))
    return 2*stability_centered/r-slope


def rounded_first_weight_upper(defect):
    q = min(4*defect, 1)
    return 2*(first_tail(Fraction(2, 3))/arb.pi()
              +first_tail(q)+first_tail(min(2*q, 1))/arb.pi())**2


def main():
    ctx.prec = 128
    endpoint = 2*first_tail(Fraction(1, 3))-first_tail(Fraction(1))
    if not endpoint > 0:
        raise ValueError("The orientation margin is not positive")
    exact_cap = 2*(first_tail(Fraction(2, 3))/arb.pi())**2
    if not exact_cap < arb(228278)/10**6:
        raise ValueError("The sharp centroid bound lies outside its reported enclosure")
    print("Positive orientation margin", endpoint)
    print("Sharp first Hermite cap", exact_cap)
    for rate, defect, printed_upper, printed_lower in (
        (Fraction(751, 1000), Fraction(1, 2000), 245017, 246622),
        (Fraction(19, 25), Fraction(1, 4000), 236985, 239687),
        (Fraction(77, 100), Fraction(1, 20000), 230182, 231339),
    ):
        upper = rounded_first_weight_upper(defect)
        lower = simplex_first_floor(rate)
        if not (lower > upper and upper < arb(printed_upper)/10**6
                and lower > arb(printed_lower)/10**6):
            raise ValueError(f"The antipodal reserve failed at {rate}")
        print(rate, defect, "margin", lower-upper)


if __name__ == "__main__":
    main()

