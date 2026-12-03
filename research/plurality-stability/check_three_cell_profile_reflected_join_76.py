"""Verify the strong .76 reserve and the reflected-curvature join."""

from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_ellipsoidal_priced_phase as priced
import check_three_cell_profile_sine_larger_reserve as reserve
import check_three_cell_sharp_reflected_curvature as curvature


LEFT = Q(1513, 2000)
RIGHT = Q(19, 25)
LEFT_RESERVE = Q(24, 2_500_000)
RIGHT_RESERVE = Q(1, 1600)
RADIAL_BOUNDS = tuple(map(Q, ("1.85", "1.50", "1.34", ".95", ".49", ".05")))
ANGULAR_BOUND = Q(583, 100)
RECEIPT = Path(__file__).with_name("three_cell_profile_reflected_join_76_verification.json.xz")
LEFT_ARCHIVE = priced.RECEIPT.with_name("three_cell_ellipsoidal_priced_phase_extra_verification.json.xz")


def proof_pins():
    files = (Path(__file__), Path(curvature.__file__), Path(curvature.head.__file__),
             LEFT_ARCHIVE)
    return (reserve.proof_pins()
            | {path.name: sha256(path.read_bytes()).hexdigest() for path in files})


def read_receipt(path):
    return json.loads(lzma.decompress(path.read_bytes()))


def verify_left():
    tape = read_receipt(LEFT_ARCHIVE)
    if tape["source_sha256"] != priced.pins():
        raise ValueError("The corrected left endpoint proof inputs differ.")
    last = next(s for s in tape["slabs"]
                if tuple(map(Q, s["rho"])) == (Q(121, 160), LEFT))
    if (last["angular_budget_lower"] is not None
            or not last["joint_tilted_means"]
            or not arb(last["total_upper"]) < curvature.enclose(2-Q(1, 100_000))):
        raise ValueError("The left endpoint lacks its fixed-threshold norm comparison.")
    if priced.base.cubic.ROWS != 96:
        raise ValueError("Unexpected degree in the initial radial row.")
    transfer = (arb(3025)/3026)**96
    if not transfer > arb(24)/25:
        raise ValueError("Insufficient transfer of the slab reserve to the singleton row.")
    print("Left norm", last["total_upper"], "singleton row transfer >", transfer.lower(),
          flush=True)


def verify_curvature():
    r, s = map(curvature.enclose, (LEFT, RIGHT))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and curvature.flat.flat_row_lower(arb(7))
            > curvature.enclose(curvature.flat.EXTERIOR_FLOOR)):
        raise ValueError("The flat exterior row or the nonnegative high-degree curvature failed.")
    loss = arb(0)
    with (patch.object(curvature, "RADIAL_BOUNDS", RADIAL_BOUNDS),
          patch.object(curvature, "JOINED_HEAD_BOUND", ANGULAR_BOUND)):
        for endpoint in (LEFT, RIGHT):
            data = curvature.head.initial_row_data(endpoint, endpoint)
            curvature.certify_blocks(data, u, v, 10_000)
            for j in range(8):
                subinterval = (u+j*(v-u)/8).union(u+(j+1)*(v-u)/8)
                loss = max(loss, curvature.row_loss_cap(data, subinterval, 3000, Q(9, 32)))
        curvature.check_joint_ratio()
    constant = loss+curvature.enclose(ANGULAR_BOUND)
    quarter_chord = constant*(v-u)**2/8
    allowance = (curvature.enclose(LEFT_RESERVE).sqrt()
                 +curvature.enclose(RIGHT_RESERVE).sqrt())**2
    if not (constant < arb(9_188)/1000 and quarter_chord < arb("0.000183207312")
            and allowance-4*quarter_chord > arb("0.00005669008")):
        raise ValueError("The endpoint reserves do not give the asserted chord margin.")
    print("Reflected curvature", constant, "quarter chord", quarter_chord,
          "strict coefficient margin", allowance-4*quarter_chord, flush=True)


def verify_right(tape):
    if tape["source_sha256"] != proof_pins():
        raise ValueError("The join receipt proof inputs differ.")
    if Q(tape["adverse_reserve"]) != RIGHT_RESERVE:
        raise ValueError("The right endpoint reserve differs.")
    slab = tape["slab"]
    if tuple(map(Q, slab["rho"])) != (RIGHT, RIGHT) or not slab["joint_tilted_means"]:
        raise ValueError("Wrong scope for the right endpoint replay.")
    if reserve.mean_cap.coupled.interval.proof.phase.proof is not priced:
        raise ValueError("The reserve wrapper does not patch the priced phase proof.")
    with patch.object(reserve, "RESERVE", RIGHT_RESERVE), reserve.relative_reserve():
        checked = priced.certify_slab(RIGHT, RIGHT, slab["stages"],
                                     slab["ellipsoid_fields"], use_tilt_means=True)
        if checked != slab:
            raise ValueError("The right reserve replay differs from the retained receipt.")
        if (checked["angular_budget_lower"] is not None
                or not arb(checked["total_upper"]) < curvature.enclose(2-RIGHT_RESERVE)
                or not arb(checked["total_upper"]) < arb("1.965409452602")):
            raise ValueError("The right endpoint lacks its directed norm comparison.")
    print("Right reserve", RIGHT_RESERVE, "norm", checked["total_upper"],
          "updates", len(checked["stages"]), flush=True)


def main():
    ctx.prec = 128
    verify_left()
    verify_curvature()
    verify_right(read_receipt(RECEIPT))
    print("Reflected chord verified throughout", LEFT, RIGHT, flush=True)


if __name__ == "__main__":
    main()
