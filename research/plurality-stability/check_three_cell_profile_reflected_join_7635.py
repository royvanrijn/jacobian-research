"""Replay the ordinary .7635 anchor and the reflected chord from .76."""

from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_profile_reflected_join_76 as left_join
import check_three_cell_profile_sine_mean_cap as mean_cap
import check_three_cell_sharp_reflected_curvature as curvature


LEFT = Q(19, 25)
RIGHT = Q(1527, 2000)
LEFT_RESERVE = Q(1, 1600)
RIGHT_RESERVE = Q(1, 100_000)
RADIAL_BOUNDS = tuple(map(Q, ("1.84", "1.48", "1.32", ".96", ".52", ".08")))
ANGULAR_BOUND = Q(583, 100)
MEAN_FIRST_STAGE = 0
MEAN_GAIN_FLOOR = 70
TRIAL_GAINS = tuple(Q(n,50) for n in range(169,MEAN_GAIN_FLOOR-1,-1))
RECEIPT = Path(__file__).with_name("three_cell_profile_reflected_join_7635_verification.json.xz")


def proof_pins():
    paths = (Path(__file__),left_join.RECEIPT)
    return (left_join.proof_pins() | mean_cap.proof_pins()
            | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths})


def read_receipt(path):
    return json.loads(lzma.decompress(path.read_bytes()))


def verify_left():
    tape = read_receipt(left_join.RECEIPT)
    if tape["source_sha256"] != left_join.proof_pins():
        raise ValueError("The stronger left endpoint inputs differ.")
    slab = tape["slab"]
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
    if not (constant < arb("9.116") and quarter_chord < arb("0.000188772452")
            and allowance-4*quarter_chord > arb("0.00003802407")):
        raise ValueError("The endpoint reserves do not give the asserted reflected chord.")
    print("Reflected curvature",constant,"quarter chord",quarter_chord,
          "strict coefficient margin",allowance-4*quarter_chord,flush=True)


def skip_optional_shift(_data,_direction,_bins,_slope,incumbent):
    return incumbent


def verify_right(tape):
    if (tape["source_sha256"] != proof_pins()
            or Q(tape["adverse_reserve"]) != RIGHT_RESERVE
            or tape["first_mean_cap_stage"] != MEAN_FIRST_STAGE
            or tape["floor_minimum"] != MEAN_GAIN_FLOOR):
        raise ValueError("The right endpoint proof inputs differ.")
    slab = tape["comparison"]
    if tuple(map(Q,slab["rho"])) != (RIGHT,RIGHT) or not slab["joint_tilted_means"]:
        raise ValueError("Wrong scope for the right endpoint replay.")
    interval = mean_cap.coupled.interval
    mean_cap.floor.certify_pointwise()
    mean_cap.floor.certify_gains()
    interval.polynomial.polynomial.main()
    phase = interval.proof.phase
    activations = []
    hook = mean_cap.hook(phase.extracted,MEAN_FIRST_STAGE,activations)
    with (patch.object(mean_cap,"TRIAL_GAINS",TRIAL_GAINS),
          patch.dict(interval.polynomial.reprice.__globals__,extracted=hook),
          patch.object(interval.proof.SHIFTED,"clipping_cap",skip_optional_shift)):
        result = interval.polynomial.certify_slab(
            RIGHT,RIGHT,slab["stages"],slab["ellipsoid_fields"],use_tilt_means=True)
    if result != slab or activations != tape["mean_cap_activations"]:
        raise ValueError("The right endpoint stages and mean-cap activations do not replay.")
    if (result["angular_budget_lower"] is not None
            or not arb(result["total_upper"]) < curvature.enclose(2-RIGHT_RESERVE)
            or not arb(result["total_upper"]) < arb("1.984847697231")):
        raise ValueError("The right endpoint lacks its fixed-threshold norm comparison.")
    print("Right reserve",RIGHT_RESERVE,"norm",result["total_upper"],
          "updates",len(result["stages"]),"mean-cap activations",activations,flush=True)


def main():
    ctx.prec = 128
    verify_left()
    verify_curvature()
    verify_right(read_receipt(RECEIPT))
    print("Reflected chord verified throughout",LEFT,RIGHT,flush=True)


if __name__ == "__main__":
    main()
