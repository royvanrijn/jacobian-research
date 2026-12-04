"""Replay the fixed later stage signed sine gains."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from math import inf, nextafter
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_joint_signed_sine_pricing as joint

high = joint.high
proof = joint.proof
signed = joint.signed
RESERVE = Q(1, 100000)
BASIS = 12
SCOPES = (
    (Q(98, 125), 65, Q(31, 10), Q(3, 20), Q(19, 5), "scalar", 130),
    (Q(1561, 2000), 55, Q(63, 20), Q(77, 500), Q(14, 5), "full", 102),
    (Q(98, 125), 79, Q(16, 5), Q(13, 100), Q(393, 100), "scalar", 148),
    (Q(1561, 2000), 87, Q(33, 10), Q(109, 1000), Q(393, 100), "scalar", 140),
    (Q(98, 125), 92, Q(33, 10), Q(13, 125), Q(393, 100), "scalar", 154),
    (Q(98, 125), 112, Q(67, 20), Q(89, 1000), Q(393, 100), "scalar", 149),
    (Q(98, 125), 128, Q(169, 50), Q(19, 250), Q(393, 100), "scalar", 163),
    (Q(98, 125), 184, Q(171, 50), Q(13, 250), Q(393, 100), "scalar", 276),
)
RECEIPT = Path(__file__).with_name("three_cell_late_signed_sine_gains_verification.json.xz")


def proof_pins():
    path = Path(__file__)
    return joint.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def serialized_scope(spec):
    rate, index, gain, cut, price, branch, count = spec
    return [str(rate), index, str(RESERVE), str(gain), str(cut), str(price), branch, count]


def verify_stage(rate, index, stage, receipt):
    matches = [spec for spec in SCOPES if spec[:2] == (Q(rate), index)]
    if len(matches) != 1:
        raise ValueError("This checker has no fixed support at the supplied stage")
    spec = matches[0]
    _, _, gain, cut, price, branch, leaf_count = spec
    if receipt["scope"] != serialized_scope(spec) or receipt["stage"] != stage:
        raise ValueError("The live stage differs from the fixed support input")
    if signed.RESERVE != RESERVE or not 0 < cut < Q(stage["amplitude_bound"]):
        raise ValueError("Changed adverse reserve or low amplitude scope")
    rate = proof.exact(Q(rate))
    price = proof.exact(price)
    if branch == "full":
        ellipse = high.full_resolvent(rate, stage, price,
                                     reserve=proof.exact(RESERVE), panels=1400)
        high.verify_low_amplitude(stage, proof.exact(cut), gain, *ellipse[:3], bins=128)
    else:
        high.singleton.resolvent.low_branch(stage, price, rate, cut, gain)

    rows = receipt["cover"]
    if len(rows) != leaf_count:
        raise ValueError("Incomplete fixed outer support")
    proof.check_cover_partition([(encoded, dyadic) for encoded, dyadic, _ in rows], [])
    metric = joint.verified_metric(stage, receipt["witness"], BASIS)
    upper = arb(0)
    overrides = {269: (1900, 235)} if index == 184 else {}
    if receipt.get("quadrature_overrides", {}) != {
        str(i): list(mesh) for i, mesh in overrides.items()
    }:
        raise ValueError("The fixed outer-box mesh changed")
    for row_index, (encoded, dyadic, alpha) in enumerate(rows):
        cell = proof.decode_box(encoded)
        if (len(dyadic) != 12 or dyadic[7] != 1 << 27
                or any(type(a) is not int for a in dyadic)):
            raise ValueError("Invalid signed price")
        field = joint.make_field(metric, alpha)
        prices = [arb(a) / (1 << 27) for a in dyadic]
        with patch.multiple(signed, GAIN=gain, CUT=cut):
            meshes = [(380, 54), (760, 95), (1500, 190)]
            if row_index in overrides:
                meshes.append(overrides[row_index])
            for panels, grid in meshes:
                oracle = signed.SignedFieldOracle(stage, rate, panels, grid, field)
                cap = signed.box_upper(oracle, stage, cell, prices)
                if cap < arb(9) / 4:
                    upper = max(upper, cap)
                    break
            else:
                raise ValueError(f"Unverified signed outer box {encoded}")
    return nextafter(float(upper), inf)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    ctx.prec = 128
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"] != proof_pins():
        raise ValueError("Changed proof dependencies")
    if [r["scope"] for r in tape["records"]] != [serialized_scope(s) for s in SCOPES]:
        raise ValueError("The eight fixed support records are required")
    high.mean_cap.floor.certify_pointwise()
    high.mean_cap.floor.certify_gains()
    for spec, record in zip(SCOPES, tape["records"], strict=True):
        rate, index = spec[:2]
        upper = verify_stage(rate, index, record["stage"], record)
        if not upper < 2.25:
            raise ValueError("The fixed full-cover upper bound missed 9/4")
        print("Fixed full cover at", rate, "stage", index, "upper", upper, flush=True)


if __name__ == "__main__":
    main()
