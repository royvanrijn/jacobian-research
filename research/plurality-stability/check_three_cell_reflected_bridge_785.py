#!/usr/bin/env python3
"""Directed curvature allowance for joining the strong 39/50 reserve to 157/200."""

from fractions import Fraction
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_sharp_reflected_curvature as curvature


def main():
    ctx.prec = 128
    lower, upper = Fraction(39, 50), Fraction(157, 200)
    r, s = map(curvature.enclose, (lower, upper))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    assert 3*v*v < 5
    flat = curvature.head.flat
    assert 10*r > 7 and flat.flat_row_lower(arb(7)) > flat.base.enclose(flat.EXTERIOR_FLOOR)
    bounds = tuple(map(Fraction, ("1.80", "1.42", "1.29", "1.04", "0.68", "0.31")))
    head = Fraction(615, 100)
    with patch.multiple(curvature, RADIAL_BOUNDS=bounds, JOINED_HEAD_BOUND=head):
        curvature.check_joint_ratio()
        loss = arb(0)
        for endpoint in (lower, upper):
            data = curvature.head.initial_row_data(endpoint, endpoint)
            curvature.certify_blocks(data, u, v, 10_000)
            for i in range(8):
                t = (u+i*(v-u)/8).union(u+(i+1)*(v-u)/8)
                loss = max(loss, curvature.row_loss_cap(data, t, 3000, Fraction(9, 32)))
    constant = loss + curvature.enclose(head)
    chord = constant*(v-u)**2/2
    assert constant < arb("9.044")
    assert chord < arb("0.001941") < arb(1)/400
    print("Combined upper curvature", constant.upper(), "chord allowance", chord.upper())


if __name__ == "__main__":
    main()
