"""Replay the strong .7655 anchor and the reflected chord from .7635."""

from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_profile_reflected_join_7635 as left_join
import check_three_cell_profile_sine_larger_reserve as reserve
import check_three_cell_tilted_resolvent_sine as resolvent
import three_cell_sine_tilted_resolvent as moment_resolvent
import check_three_cell_profile_sine_mean_cap as mean_cap
import check_three_cell_sharp_reflected_curvature as curvature


LEFT = Q(1527, 2000)
RIGHT = Q(1531, 2000)
LEFT_RESERVE = Q(1, 100_000)
RIGHT_RESERVE = Q(1, 780)
RADIAL_BOUNDS = tuple(map(Q, ("1.82", "1.45", "1.30", ".96", ".53", ".10")))
ANGULAR_BOUND = Q(583, 100)
MEAN_FIRST_STAGE = 0
MEAN_GAIN_FLOOR = 70
TRIAL_GAINS = tuple(Q(n,50) for n in range(169,MEAN_GAIN_FLOOR-1,-1))
RECEIPT = Path(__file__).with_name("three_cell_profile_reflected_join_7655_verification.json.xz")


def proof_pins():
    paths = (Path(__file__),left_join.RECEIPT,Path(resolvent.__file__),
             Path(moment_resolvent.__file__))
    return (left_join.proof_pins() | reserve.proof_pins()
            | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths})


def read_receipt(path):
    return json.loads(lzma.decompress(path.read_bytes()))


def verify_left():
    tape = read_receipt(left_join.RECEIPT)
    if tape["source_sha256"] != left_join.proof_pins():
        raise ValueError("The left endpoint proof inputs differ.")
    slab = tape["comparison"]
    if (Q(tape["adverse_reserve"]) != LEFT_RESERVE
            or tuple(map(Q,slab["rho"])) != (LEFT,LEFT)
            or slab["angular_budget_lower"] is not None
            or not arb(slab["total_upper"]) < curvature.enclose(2-LEFT_RESERVE)):
        raise ValueError("The left reserve is not the earlier singleton norm comparison.")


def verify_curvature():
    r,s = map(curvature.enclose,(LEFT,RIGHT))
    u,v = r/(1-r*r).sqrt(),s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and curvature.flat.flat_row_lower(arb(7))
            > curvature.enclose(curvature.flat.EXTERIOR_FLOOR)):
        raise ValueError("The flat exterior or the nonnegative high-degree curvature failed.")
    loss = arb(0)
    with (patch.object(curvature,"RADIAL_BOUNDS",RADIAL_BOUNDS),
          patch.object(curvature,"JOINED_HEAD_BOUND",ANGULAR_BOUND)):
        for endpoint in (LEFT,RIGHT):
            row = curvature.head.initial_row_data(endpoint,endpoint)
            curvature.certify_blocks(row,u,v,10_000)
            for j in range(8):
                subinterval = (u+j*(v-u)/8).union(u+(j+1)*(v-u)/8)
                loss = max(loss,curvature.row_loss_cap(row,subinterval,3000,Q(9,32)))
        curvature.check_joint_ratio()
    constant = loss+curvature.enclose(ANGULAR_BOUND)
    quarter_chord = constant*(v-u)**2/8
    allowance = (curvature.enclose(LEFT_RESERVE).sqrt()+curvature.enclose(RIGHT_RESERVE).sqrt())**2
    if not (constant < arb("9.045") and quarter_chord < arb("0.000063024555")
            and allowance-4*quarter_chord > arb("0.00126640")):
        raise ValueError("The endpoint reserves do not give the asserted reflected chord.")
    print("Reflected curvature",constant,"quarter chord",quarter_chord,
          "strict coefficient margin",allowance-4*quarter_chord,flush=True)


def verify_right(tape):
    if (tape["source_sha256"] != proof_pins()
            or Q(tape["adverse_reserve"]) != RIGHT_RESERVE):
        raise ValueError("The right endpoint proof inputs differ.")
    record = tape["record"]
    slab = record["comparison"]
    supports = record["checks"]
    if (tuple(map(Q,slab["rho"])) != (RIGHT,RIGHT)
            or not slab["joint_tilted_means"]
            or record["first_mean_cap_stage"] != MEAN_FIRST_STAGE
            or len(supports) != 1
            or supports[0]["stage_index"] != 25
            or Q(supports[0]["gain"]) != Q(11,5)
            or "resolvent_price" not in supports[0]
            or not supports[0]["result"][0] < 2.25):
        raise ValueError("The right endpoint scope or support tape differs.")
    interval = mean_cap.coupled.interval
    mean_cap.floor.certify_pointwise()
    mean_cap.floor.certify_gains()
    interval.polynomial.polynomial.main()
    with (patch.object(reserve,"RESERVE",RIGHT_RESERVE), reserve.relative_reserve(),
          patch.object(mean_cap,"TRIAL_GAINS",TRIAL_GAINS),
          patch.object(interval,"_check",resolvent._check)):
        summary = mean_cap.replay_slab(record)
    if (slab["angular_budget_lower"] is not None
            or not arb(summary["norm"]) < curvature.enclose(2-RIGHT_RESERVE)
            or not arb(summary["norm"]) < arb("1.971806641028")):
        raise ValueError("The right endpoint lacks its fixed-threshold norm comparison.")
    print("Right reserve",RIGHT_RESERVE,summary,flush=True)


def main():
    ctx.prec = 128
    verify_left()
    verify_curvature()
    verify_right(read_receipt(RECEIPT))
    print("Reflected chord verified throughout",LEFT,RIGHT,flush=True)


if __name__ == "__main__":
    main()
