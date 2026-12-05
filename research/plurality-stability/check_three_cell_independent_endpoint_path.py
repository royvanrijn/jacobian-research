"""Check the scalar margins for the independent endpoint path."""
from fractions import Fraction
from math import comb

from flint import arb, ctx


def simplex_disagreement(r):
    return arb(2) / 3 - 3 / (4 * arb.pi() ** 2) * (
        (-r).acos() ** 2 - (r / 2).acos() ** 2
    )


def as_ball(value):
    return arb(value.numerator) / value.denominator


def fair_type_slack(steps, width):
    capacity = Fraction(2, 3)
    zero = Fraction(0)
    total = zero
    for changes in range(steps + 1):
        variation = width * changes
        if changes % 2:
            slack = max(zero, variation - capacity)
        else:
            slack = (
                max(zero, variation - capacity + width)
                + max(zero, variation - capacity - width)
            ) / 2
        total += Fraction(comb(steps, changes), 2 ** steps) * slack
    return total


def certify():
    ctx.prec = 100
    lower = arb(197) / 200
    upper = arb(1971) / 2000
    assert lower > (arb.pi() / 18).cos()
    assert 1 - upper / (arb.pi() / 20).cos() > arb(1) / 500
    assert 1 - upper > arb(1) / 100
    assert arb(10 ** 7).log() < 17
    assert arb(34).sqrt() < 6
    assert fair_type_slack(10, Fraction(4, 25)) == Fraction(1499, 7680)
    anchor = 10 * simplex_disagreement(lower) - arb(2) / 3
    assert anchor < arb(153) / 1000
    assert simplex_disagreement(upper) > arb(161) / 2000
    mesh = 10 ** 7
    path_error = 11 * (Fraction(46 * 500, 4 * mesh) + Fraction(1, 2 * mesh))
    pair_error = 2 * (Fraction(46 * 100, 4 * mesh) + Fraction(1, 2 * mesh))
    margin = Fraction(1499, 7680) - Fraction(8, 5) * path_error - Fraction(153, 1000)
    assert margin > Fraction(3, 100)
    assert Fraction(4, 25) * pair_error < Fraction(1, 2000)
    print("Independent endpoint path margin:", as_ball(margin))
    print("Certified [197/200, 1971/2000] for every integer mesh n >= 10^7")


if __name__ == "__main__":
    certify()
