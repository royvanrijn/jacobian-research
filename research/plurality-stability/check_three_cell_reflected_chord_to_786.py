"""Verify the conditional reflected join from 98/125 to 393/500."""

from fractions import Fraction as Q
import json
import lzma
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_profile_reflected_join_784 as left_anchor
import check_three_cell_sharp_reflected_curvature as curvature

LEFT, RIGHT = Q(98, 125), Q(393, 500)
LEFT_RESERVE, RIGHT_RESERVE = Q(1, 100000), Q(1, 4000)
ANGULAR = Q(61, 10)
RADIAL = tuple(map(Q, ("1.78", "1.42", "1.29", "1.07", ".75", ".33")))


def check_left_anchor():
    tape = json.loads(lzma.decompress(left_anchor.RECEIPT.read_bytes()))
    record = tape["record"]["comparison"]
    if (tape["source_sha256"] != left_anchor.proof_pins()
            or tape["scope"] != [str(LEFT), str(LEFT_RESERVE)]
            or record["rho"] != [str(LEFT)]*2
            or record["angular_budget_lower"] is not None
            or not arb(record["total_upper"]) < curvature.enclose(2-LEFT_RESERVE)):
        raise ValueError("The fixed checked left terminal reserve changed")


def check_curvature():
    r, s = map(curvature.enclose, (LEFT, RIGHT))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and curvature.flat.flat_row_lower(arb(7))
            > curvature.enclose(curvature.flat.EXTERIOR_FLOOR)):
        raise ValueError("The flat exterior or nonnegative high-degree curvature failed")
    loss = arb(0)
    with patch.multiple(curvature, RADIAL_BOUNDS=RADIAL, JOINED_HEAD_BOUND=ANGULAR):
        for endpoint in (LEFT, RIGHT):
            row = curvature.head.initial_row_data(endpoint, endpoint)
            curvature.certify_blocks(row, u, v, 10_000)
            for k in range(8):
                subinterval = (u+k*(v-u)/8).union(u+(k+1)*(v-u)/8)
                loss = max(loss, curvature.row_loss_cap(row, subinterval, 3000, Q(9,32)))
        curvature.check_joint_ratio()
    constant = loss+curvature.enclose(ANGULAR)
    charge = constant*(v-u)**2/2
    allowance = (curvature.enclose(LEFT_RESERVE).sqrt()+curvature.enclose(RIGHT_RESERVE).sqrt())**2
    if not (constant < arb("8.917311290") and charge < arb(".000315532501")
            and allowance-charge > arb(".000044467499")):
        raise ValueError("The fixed conditional chord margin failed")
    print("Conditional reflected chord", LEFT, RIGHT, "curvature", constant,
          "charge", charge, "margin", allowance-charge, flush=True)


if __name__ == "__main__":
    ctx.prec = 128
    check_left_anchor()
    check_curvature()
