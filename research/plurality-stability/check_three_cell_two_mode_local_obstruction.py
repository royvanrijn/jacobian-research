"""Directed endpoint check for the joint two-mode local obstruction."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_local_aligned_obstruction import (
    aligned_coefficient, aligned_derivative, enclose, quadrant_integrals,
)


def main():
    ctx.prec = 220
    r0 = enclose(Fraction(199, 200))
    noise = (1 - r0**2).sqrt()
    assert noise < arb(".1")
    derivative = max(
        aligned_derivative((arb(k)/1000).union(arb(k+1)/1000)).upper()
        for k in range(100)
    )
    assert derivative < 0
    Z, twice_slope, _ = quadrant_integrals(arb(1)/4)
    loss = Z - 3*twice_slope/8
    aligned = aligned_coefficient(noise)
    assert aligned > arb(".35806")
    assert loss < arb(".35332")
    assert aligned - loss > arb(".00474")
    print("aligned lower at 199/200", aligned.lower())
    print("maximal derivative in noise coordinates", derivative)
    print("uniform joint two-mode loss upper", loss.upper())
    print("uniform singular-direction margin lower", (aligned-loss).lower())


if __name__ == "__main__":
    main()
