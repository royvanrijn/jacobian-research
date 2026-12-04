"""Replay the complete signed sine support at the fixed 98/125 stage."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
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
RATE = joint.RATE
STAGE = joint.STAGE
GAIN = joint.GAIN
CUT = joint.CUT
PRICE = joint.PRICE
RESERVE = joint.RESERVE
BASIS = 12
RECEIPT = Path(__file__).with_name("three_cell_signed_sine_gain_784_verification.json.xz")


def proof_pins():
    path = Path(__file__)
    return joint.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def checked_field_upper(stage, selected, metric):
    ctx.prec = 128
    rate = proof.exact(RATE)
    maximum = arb(0)
    for encoded, dyadic, alpha in selected:
        cell = proof.decode_box(encoded)
        if (len(dyadic) != 12 or dyadic[7] != 1 << 27
                or any(type(a) is not int for a in dyadic)):
            raise ValueError("Invalid signed price")
        field = joint.make_field(metric, alpha)
        prices = [arb(a) / (1 << 27) for a in dyadic]
        with patch.multiple(signed, GAIN=GAIN, CUT=CUT):
            for panels, grid in ((380, 54), (760, 95), (1500, 190)):
                oracle = signed.SignedFieldOracle(stage, rate, panels, grid, field)
                cap = signed.box_upper(oracle, stage, cell, prices)
                if cap < arb(9) / 4:
                    maximum = max(maximum, cap)
                    break
            else:
                raise ValueError(f"Unverified signed outer box {encoded}")
    return nextafter(float(maximum), inf)


def check_chunk(job):
    kind, stage, tape, group, metric = job
    ctx.prec = 128
    if kind == "signed":
        C, growth, normal, weights = metric
        decoded = ([[proof.a_row(x) for x in row] for row in C], proof.a_row(growth),
                   [proof.a_row(x) for x in normal], [proof.a_row(x) for x in weights])
        return checked_field_upper(stage, group, decoded)
    with patch.object(high, "RATE", RATE):
        value, _ = high.high_chunk((stage, tape, group, 0))
    return nextafter(value, inf)


def verify_stage(rate, stage_index, stage, tape, workers=1):
    """Check all prices on the caller's exact live stage before applying the gain."""
    scope = [str(RATE), STAGE, str(RESERVE), str(GAIN), str(CUT), str(PRICE)]
    if (Q(rate) != RATE or stage_index != STAGE or tape["scope"] != scope
            or tape["stage"] != stage or not tape["full_cover"]):
        raise ValueError("Changed correlation, live stage or support scope")
    if signed.RESERVE != RESERVE or not 0 < CUT < Q(stage["amplitude_bound"]):
        raise ValueError("Changed relative reserve or low-amplitude cutoff")
    if tape["source_sha256"] != proof_pins():
        raise ValueError("Changed proof dependencies")
    cover = tape["cover"]
    passed, analytic = cover["passed"], cover["rejected"]
    ordinary = [(a, b) for a, b, field in passed if field is None]
    fields = [(a, b, field) for a, b, field in passed if field is not None]
    if (len(ordinary), len(fields), len(analytic)) != (765, 165, 4):
        raise ValueError("Incomplete fixed support")
    proof.check_cover_partition([(a, b) for a, b, _ in passed], analytic)
    high.singleton.resolvent.low_branch(
        stage, proof.exact(PRICE), proof.exact(RATE), CUT, GAIN)
    with patch.multiple(signed, GAIN=GAIN, CUT=CUT):
        signed.check_analytic(stage, analytic)
    C, growth, normal, weights = joint.verified_metric(stage, tape["witness"], BASIS)
    ep = proof.endpoints
    metric = ([[ep(x) for x in row] for row in C], ep(growth),
              [ep(x) for x in normal], [ep(x) for x in weights])
    jobs = []
    for kind, selected in (("ordinary", ordinary), ("signed", fields)):
        length = (len(selected) + workers - 1) // workers
        jobs.extend((kind, stage, tape, selected[i:i+length], metric)
                    for i in range(0, len(selected), length))
    if workers == 1:
        outputs = list(map(check_chunk, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            outputs = list(pool.map(check_chunk, jobs))
    return max(outputs)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    ctx.prec = 128
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    high.mean_cap.floor.certify_pointwise()
    high.mean_cap.floor.certify_gains()
    value = verify_stage(RATE, STAGE, tape["stage"], tape, args.workers)
    if not value < 2.25:
        raise ValueError("The fixed full-cover upper bound missed 9/4")
    print("Fixed full cover at", RATE, "stage", STAGE, "upper", value, flush=True)


if __name__ == "__main__":
    main()
