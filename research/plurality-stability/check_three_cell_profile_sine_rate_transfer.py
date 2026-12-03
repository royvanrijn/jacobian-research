"""Verify the initial-row and rate-transfer constants for the 77/100 anchor."""

from fractions import Fraction

from flint import arb, ctx

import check_three_cell_flat_row_spectral as flat


def verify_row(rate):
    base = flat.base
    angular = base.cc10.proof.spent.sharp_moments(base.cubic.BAND.mode_order)
    _, kappa, _, _, row, _, _ = flat.flat_parts(
        base.enclose(rate), rate, rate, angular, base.cubic.ROWS,
        base.cc10.INITIAL_GAIN, Fraction(0),
    )
    floor = arb(1)/50
    if not (all(coefficient > 0 for coefficient in row)
            and row[0]*(-kappa).exp()/4 > floor
            and base.enclose(flat.EXTERIOR_FLOOR) > floor):
        raise ValueError("The initial row lacks the stated small-radius or exterior bound")
    for j in range(32, 320):
        lo, hi = arb(j)/32, arb(j+1)/32
        minimum = lo*sum(coefficient*lo**i for i, coefficient in enumerate(row))
        minimum *= (-kappa*hi**2).exp()/4
        if not minimum > floor:
            raise ValueError(f"The initial-row floor failed on panel {j}")


def main():
    ctx.prec = 128
    rate = Fraction(77, 100)
    width = Fraction(3, 10**10)
    verify_row(rate)
    d = 1-rate**2
    assert rate-width >= Fraction(3, 4)
    assert 1/d < 3 and rate/(1+rate) < Fraction(9, 20)
    assert Fraction(3, 4)*d > Fraction(1, 4)
    moment0 = 50*(2+10)
    reserve = Fraction(1, 100000)
    assert (1-16*width)*reserve > 16*width*3*moment0
    print(f"Directed row and reserve transfer pass on [{rate-width},{rate}].")


if __name__ == "__main__":
    main()
