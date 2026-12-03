"""Verify the initial-row and rate-transfer constants for the 77/100 anchor."""

from fractions import Fraction

from flint import arb, ctx

import check_three_cell_flat_row_spectral as flat


def transfer_integral(rate):
    base = flat.base
    angular = base.cc10.proof.spent.sharp_moments(base.cubic.BAND.mode_order)
    _, kappa, _, _, row, _, _ = flat.flat_parts(
        base.enclose(rate), rate, rate, angular, base.cubic.ROWS,
        base.cc10.INITIAL_GAIN, Fraction(0),
    )
    exterior = base.enclose(flat.EXTERIOR_FLOOR)
    rate = base.enclose(rate)
    decay = (1-rate)**2
    core_end, cutoff = arb(1)/20, arb(10)
    if not (all(coefficient > 0 for coefficient in row)
            and exterior > 0 and kappa > decay > 0):
        raise ValueError("The initial row lacks the stated core and exterior bounds")
    integral = 8*core_end*((kappa-decay)*core_end**2).exp()/row[0]
    panel_width = (cutoff-core_end)/200
    for j in range(200):
        lo = core_end+j*panel_width
        hi = core_end+(j+1)*panel_width
        minimum = lo*sum(coefficient*lo**i for i, coefficient in enumerate(row))
        minimum *= (-kappa*hi**2).exp()/4
        if not minimum > 0:
            raise ValueError(f"The initial-row floor failed on panel {j}")
        mass = ((-decay*lo**2).exp()-(-decay*hi**2).exp())/decay
        integral += mass/minimum
    return (integral+(-decay*cutoff**2).exp()/(decay*exterior)).upper()


def main():
    ctx.prec = 128
    rate = Fraction(77, 100)
    width = Fraction(1, 10**8)
    integral = transfer_integral(rate)
    if not integral < 70:
        raise ValueError("The initial-row transfer integral exceeds the stated cutoff")
    d = 1-rate**2
    assert rate-width >= Fraction(3, 4)
    assert Fraction(3, 4)*d > Fraction(3, 10)
    loss = Fraction(40, 3)*width
    reserve = Fraction(1, 100000)
    assert (1-loss)*reserve > loss*70
    print("Transfer integral upper bound:", integral)
    print(f"Directed row and reserve transfer pass on [{rate-width},{rate}].")


if __name__ == "__main__":
    main()
