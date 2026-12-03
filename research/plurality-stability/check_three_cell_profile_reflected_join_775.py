"""Verify the reflected interpolation between the fixed 0.7655 and 0.775 reserves."""

from fractions import Fraction as Q
import json
import lzma
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_finite_strong_775 as right_anchor
import check_three_cell_profile_reflected_join_7655 as left_anchor
import check_three_cell_sharp_reflected_curvature as curvature


LEFT = Q(1531, 2000)
RIGHT = Q(31, 40)
LEFT_RESERVE = Q(1, 780)
RIGHT_RESERVE = Q(1, 500)
RADIAL_BOUNDS = tuple(map(Q, ("1.83", "1.46", "1.32", "1.01", ".63", ".24")))
JOINT_HEAD_BOUND = Q(591, 100)


def verify_anchor_scopes():
    left = left_anchor.read_receipt(left_anchor.RECEIPT)
    right = json.loads(lzma.decompress(right_anchor.RECEIPT.read_bytes()))
    left_comparison = left["record"]["comparison"]
    right_comparison = right["record"]["comparison"]
    if (Q(left["adverse_reserve"]) != LEFT_RESERVE
            or tuple(map(Q, left_comparison["rho"])) != (LEFT, LEFT)
            or left_comparison["angular_budget_lower"] is not None
            or not arb(left_comparison["total_upper"]) < curvature.enclose(2-LEFT_RESERVE)
            or left_anchor.RIGHT != LEFT or left_anchor.RIGHT_RESERVE != LEFT_RESERVE
            or left["source_sha256"] != left_anchor.proof_pins()):
        raise ValueError("The fixed left endpoint differs from the retained reserve.")
    if (Q(right["adverse_reserve"]) != RIGHT_RESERVE
            or tuple(map(Q, right_comparison["rho"])) != (RIGHT, RIGHT)
            or right_comparison["angular_budget_lower"] is not None
            or not arb(right_comparison["total_upper"]) < curvature.enclose(2-RIGHT_RESERVE)
            or right["source_sha256"] != right_anchor.proof_pins()):
        raise ValueError("The fixed right endpoint differs from the retained reserve.")


def verify_chord():
    r, s = map(curvature.enclose, (LEFT, RIGHT))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and curvature.flat.flat_row_lower(arb(7))
            > curvature.enclose(curvature.flat.EXTERIOR_FLOOR)):
        raise ValueError("The flat exterior or the nonnegative high-degree curvature failed.")
    rows = [curvature.head.initial_row_data(x, x) for x in (LEFT, RIGHT)]
    with (patch.object(curvature, "RADIAL_BOUNDS", RADIAL_BOUNDS),
          patch.object(curvature, "JOINED_HEAD_BOUND", JOINT_HEAD_BOUND)):
        for row in rows:
            curvature.certify_blocks(row, u, v, 10_000)
        curvature.check_joint_ratio()
    loss = arb(0)
    for j in range(16):
        interval = (u+j*(v-u)/16).union(u+(j+1)*(v-u)/16)
        for row in rows:
            loss = max(loss, curvature.row_loss_cap(row, interval, 3000, Q(9, 32)))
    constant = loss + curvature.enclose(JOINT_HEAD_BOUND)
    charge = constant*(v-u)**2/2
    allowance = (curvature.enclose(LEFT_RESERVE).sqrt()
                 + curvature.enclose(RIGHT_RESERVE).sqrt())**2
    if not (constant < arb("9.085427") and charge < arb(".006096661")
            and allowance-charge > arb(".000387953")):
        raise ValueError("The two verified reserves do not cover the chord.")
    print("Band", LEFT, RIGHT, "curvature", constant, "full charge", charge,
          "strict coefficient margin", allowance-charge, flush=True)


def main():
    ctx.prec = 128
    verify_anchor_scopes()
    verify_chord()


if __name__ == "__main__":
    main()
