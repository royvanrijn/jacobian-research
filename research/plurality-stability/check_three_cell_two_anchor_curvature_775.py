#!/usr/bin/env python3
"""Directed curvature and relative reserve for a join from 0.77025 to 0.775."""

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_two_anchor_curvature import flat, head_norms, initial_row_data, row_loss_cap


def main():
    ctx.prec = 128
    low, high = Fraction(3081, 4000), Fraction(31,40)
    base = flat.base
    left, right = map(base.enclose, (low, high))
    assert 10*left > 7
    assert flat.flat_row_lower(arb(7)) > base.enclose(flat.EXTERIOR_FLOOR)
    u_l = left/(1-left*left).sqrt()
    u_h = right/(1-right*right).sqrt()
    ur = u_l.union(u_h)
    assert 3*ur**2 < 5
    data = initial_row_data(low, high)
    loss = row_loss_cap(data, ur, 2000)
    neg = arb(0)
    for m, head_bound in enumerate(head_norms(data, 5), 1):
        curvature = m * ur**(m-2) * (1+ur*ur)**(-arb(m)/2-2) * (3*ur**2+1-m)
        neg += max(arb(0), curvature.upper()) * head_bound
    constant = (loss+neg).upper()
    chord = (constant*(u_h-u_l)**2/8).upper()
    row_factor = (arb(3080)/3081)**96
    assert constant < 43
    assert row_factor > arb(969)/1000
    assert chord < (arb(1)/500)*row_factor
    assert chord < arb(463)/250000
    print("Combined upper curvature", constant, "actual chord allowance", chord, "row factor", row_factor)

if __name__=="__main__":
    main()
