"""Directed D875 and D900 head Gram and cyclic trace tail constants."""

import json
from fractions import Fraction
from math import comb, factorial

from flint import arb, ctx

from check_three_cell_sharp_angular_diagonal import WITNESSES


REFERENCES = (Fraction(7, 8), Fraction(9, 10))
LEFT = Fraction(221, 250)


def physical_probes():
    entries = json.loads(WITNESSES.read_text())["point_rank_one"]
    directions = {Fraction(entry["rate"]): entry["direction"] for entry in entries}
    return tuple(
        tuple(Fraction(value, 2**24)*rate**degree
              for degree, value in enumerate(directions[rate], 1))
        for rate in REFERENCES
    )


def gram_at(rate, probes):
    left, right = probes
    weights = tuple(rate**(-2*degree) for degree in range(1, len(left)+1))
    return (
        sum(x*x*w for x, w in zip(left, weights, strict=True)),
        sum(x*y*w for x, y, w in zip(left, right, weights, strict=True)),
        sum(y*y*w for y, w in zip(right, weights, strict=True)),
    )


def shifted_probes(probes):
    """Expand (phi-phi(0))/t in associated Laguerres with parameter 2."""
    output = []
    for coefficients in probes:
        degree = len(coefficients)
        powers = [
            sum(x*Fraction((-1)**k*comb(j, k), factorial(k))
                for j, x in enumerate(coefficients, 1) if j >= k)
            for k in range(1, degree+1)
        ]
        output.append(tuple(
            sum(x*Fraction((-1)**j*factorial(m)*factorial(m+2),
                           factorial(m-j)*factorial(j+2))
                for m, x in enumerate(powers) if m >= j)
            for j in range(degree)
        ))
    return tuple(output)


def shifted_gram_at(rate, probes):
    weights = tuple((j+1)*(j+2)*rate**(-2*j-2)
                    for j in range(len(probes[0])))
    return tuple(sum(a*b*w for a, b, w in zip(probes[i], probes[k], weights, strict=True))
                 for i, k in ((0, 0), (0, 1), (1, 1)))


def verify_shifted_budget(probes):
    shifted = shifted_probes(probes)
    right = Fraction(91, 100)
    steps = 104
    for j in range(steps):
        lo = LEFT+(right-LEFT)*j/steps
        hi = LEFT+(right-LEFT)*(j+1)/steps
        original_lower = gram_at(hi, probes)
        shifted_upper = shifted_gram_at(lo, shifted)
        a, b, c = (8*x-y for x, y in zip(original_lower, shifted_upper, strict=True))
        assert a > 0 and a*c > b*b, (lo, hi)
    print("shifted head energy >= 1/8 original head energy on [.884,.91]")


def ball(q):
    return arb(q.numerator)/q.denominator


def main():
    probes = physical_probes()
    assert len(probes[0]) == len(probes[1]) == 48
    for rate, cap00, cap11 in (
        (LEFT, "0.944136", "1.142"),
        (Fraction(111, 125), "0.921194", "1.102198"),
        (Fraction(9, 10), "0.858342", "1.000001"),
        (Fraction(181, 200), "0.834493", "0.962787"),
        (Fraction(91, 100), "0.811859", "0.928205"),
    ):
        g00, g01, g11 = gram_at(rate, probes)
        determinant = g00*g11-g01*g01
        assert determinant > 0
        assert g00 < Fraction(cap00) and g11 < Fraction(cap11)
        print(rate, "Gram entries", *(float(x) for x in (g00, g01, g11)),
              "regression", float(g01/g11), "Schur", float(determinant/g11))
    verify_shifted_budget(probes)
    ctx.prec = 100
    lower, upper = ball(Fraction(9, 10)), ball(Fraction(91, 100))
    radial_cut = arb(8)
    d_lower = 1-upper**2
    constant = (arb(2)/3+arb(4)/3*
                (-lower*radial_cut**2/(1+lower)).exp())
    tail_bound = ((2*constant/d_lower).sqrt()*arb(2)/3*(1+upper)*
                  (-radial_cut**2/(2*(1+upper))).exp())
    tail = ball(Fraction(19, 10**8))
    floor = ball(Fraction(108, 10**7))
    assert tail_bound < tail
    assert (arb(1)/4-ball(Fraction(23, 100)))*floor > tail
    print("weighted radial trace tail above 8:", tail_bound,
          "lower mid-annulus factor: .23")


if __name__ == "__main__":
    main()
