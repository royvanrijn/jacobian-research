"""Replay the complete signed angular gain at the fixed .786 stage 47."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_early_hybrid_786 as early
import check_three_cell_joint_signed_sine_pricing as joint
import check_three_cell_later_hybrid_786 as later
from check_three_cell_full_tilted_residual_metric import verify_low_amplitude
from three_cell_sine_full_resolvent import full_resolvent

RATE = Q(393, 500)
RESERVE = Q(1, 4000)
GAIN = Q(59, 20)
CUT = Q(173, 1000)
STAGE = 47
F1 = Q(218571, 100000)
CALIBRATIONS = {(F1, Q(69, 100), Q(43, 50)), (F1, Q(143, 200), Q(87, 100))}
RECEIPT = Path(__file__).with_name("three_cell_stage47_hybrid_786_verification.json.xz")
proof = early.proof
signed = early.signed
exact = proof.exact
rescale = proof.phase.base.rescale


def raw_cap(stage, cell, floor):
    # FM2 and p_i(1-p_i)=sum_{j != i} p_i p_j.
    lower = [edge[0] for edge in cell[:3]]
    raw = min(Q(stage["mu_raw_profile_upper"]), Q(2, 3) - sum(lower)/4,
              Q(2, 3) - max(lower)/2)
    if not 0 <= raw <= Q(2, 3):
        raise ValueError("Invalid local second moment cap")
    mean = exact(stage["mu_mean_upper"])
    radius = (arb(2)/3).sqrt()
    if not 0 < mean < radius/2:
        raise ValueError("Invalid tilted mean cap")
    q = (arb(4)/3 - 2*radius*mean + 2*signed.square_enclosure(mean) - 3*exact(raw)).lower()
    u = (1 - q/2).upper()
    if not (0 < u <= 1 and
            2*(signed.square_enclosure((arb.pi()*u.sqrt()/2).sin())/u - 1) > exact(floor)):
        raise ValueError("The conditioned negative angular bound failed")
    return raw


conditioned_blend = rescale(early.blend_bound, "<cell-conditioned .786 signed angular blend>", {
    "shared, blend):": "shared, blend, cut, local_raw):",
    "    cut=Q(201,1000)\n": "",
    'raw*ex(stage["mu_raw_profile_upper"])': "raw*ex(local_raw)",
})


def proof_pins():
    sources = (Path(__file__), Path(later.__file__), Path(verify_low_amplitude.__code__.co_filename),
               Path(full_resolvent.__code__.co_filename))
    return early.proof_pins() | joint.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


def priced_chunk(job):
    stage, witness, rows = job
    ctx.prec = 128
    oracles = {}
    rate = exact(RATE)
    maximum = arb(0)
    with patch.multiple(signed, GAIN=GAIN, CUT=CUT, RESERVE=RESERVE):
        metric = joint.verified_metric(stage, witness, 12)
        for encoded, dyadic, coefficients in rows:
            if len(dyadic) not in (7, 12) or any(type(v) is not int for v in dyadic):
                raise ValueError("Invalid inherited prices")
            plain = len(dyadic) == 7
            if plain and coefficients is not None:
                raise ValueError("An ordinary price specifies a signed field")
            box = proof.decode_box(encoded)
            if plain:
                limit = Q(stage["amplitude_bound"])
                box[3] = tuple(CUT + v*(limit - CUT) for v in box[3])
                box[4] = tuple(exact(v)*arb.pi()/3 for v in box[4])
            prices = [arb(v)/(1 << 27) for v in dyadic]
            for panels, grid in ((380, 54), (760, 95)):
                key = (panels, grid, plain)
                if coefficients is not None:
                    field = joint.make_field(metric, coefficients)
                    oracle = signed.SignedFieldOracle(stage, rate, panels, grid, field)
                elif key in oracles:
                    oracle = oracles[key]
                elif plain:
                    oracle = oracles[key] = proof.SupportOracle(stage, rate, panels, grid)
                else:
                    zero = ([arb(0)]*3, arb(0), [[arb(0)]]*3)
                    oracle = oracles[key] = signed.SignedFieldOracle(stage, rate, panels, grid, zero)
                cap = (proof.check_box(oracle, stage, box, prices, exact(GAIN))[0] if plain else
                       signed.box_upper(oracle, stage, box, prices))
                if cap < arb(9)/4:
                    maximum = max(maximum, cap.upper())
                    break
            else:
                raise ValueError(f"Unverified inherited support {encoded}")
    return proof.endpoints(maximum)


def signed_chunk(job):
    stage, rows = job
    ctx.prec = 128
    metrics = {}
    maximum = arb(-100)
    with patch.object(signed, "RESERVE", RESERVE):
        for leaf_id, box, dyadic, blend, params, local in rows:
            if len(dyadic) != 11 or any(type(v) is not int for v in dyadic):
                raise ValueError(f"Invalid price in blended cell {leaf_id}")
            t = Q(blend)
            f1, floor, delta = calibration = tuple(map(Q, params))
            if t < 0 or f1 != F1 or type(local) is not bool:
                raise ValueError("Invalid signed angular blend")
            if local:
                if delta != Q(87, 100) or not Q(143, 200) <= floor <= 2:
                    raise ValueError("Invalid cell-conditioned calibration")
                raw = raw_cap(stage, proof.decode_box(box), floor)
                metric_params = f1, Q(143, 200), delta
            else:
                if calibration not in CALIBRATIONS:
                    raise ValueError("Invalid global calibration")
                raw = Q(stage["mu_raw_profile_upper"])
                metric_params = calibration
            if metric_params not in metrics:
                with patch.multiple(early, F1=metric_params[0], FLOOR=metric_params[1],
                                    DELTA=metric_params[2]):
                    metrics[metric_params] = early.prerequisites(stage)
            kwargs = {"GAIN": GAIN, "F1": f1, "FLOOR": floor, "DELTA": delta}
            with patch.dict(conditioned_blend.__globals__, kwargs):
                for panels, grid in ((380, 54), (760, 95), (1500, 190)):
                    cap = conditioned_blend(stage, box, dyadic, panels, grid,
                                             metrics[metric_params], t, CUT, raw)
                    if cap < 0:
                        maximum = max(maximum, cap.upper())
                        break
                else:
                    raise ValueError(f"Unverified signed angular cell {leaf_id}: {box}")
    return proof.endpoints(maximum)


def replay(tape, pool, workers):
    if (tape["rho"], tape["reserve"], tape["stage_index"], tape["gain"], tape["low_a"]) != (
            str(RATE), str(RESERVE), STAGE, str(GAIN), str(CUT)):
        raise ValueError("Changed exact stage-47 scope")
    if tape["full_metric_low"] != {"price": "3", "reserve": str(RESERVE), "panels": 1400,
                                   "bins": 128}:
        raise ValueError("Changed full-residual low branch")
    state = tape["stage"]
    priced, analytic, blended = tape["cover"]["passed"], tape["cover"]["rejected"], tape["blend_cover"]
    if (len(priced), len(analytic), len(blended), sum(row[-1] for row in blended)) != (726, 2, 237, 12):
        raise ValueError("Changed branch counts")
    proof.check_cover_partition([[row[0], row[1]] for row in priced] +
                                [[row[1], row[2]] for row in blended], analytic)
    resolution = full_resolvent(exact(RATE), state, arb(3), reserve=exact(RESERVE), panels=1400)
    raw = verify_low_amplitude(state, exact(CUT), GAIN, *resolution[:3], bins=128)
    if not raw < exact(Q(34297, 500000)):
        raise ValueError("Unverified low-amplitude branch")
    with patch.multiple(signed, GAIN=GAIN, CUT=CUT):
        signed.check_analytic(state, analytic)

    priced_jobs = [(state, tape["witness"], box) for box in later.partition(priced, workers)]
    signed_jobs = [(state, box) for box in later.partition(blended, workers)]
    upper = max(map(proof.a_row, pool.map(priced_chunk, priced_jobs)))
    negative = max(map(proof.a_row, pool.map(signed_chunk, signed_jobs)))
    if not (upper < arb(9)/4 and negative < 0):
        raise ValueError("Incomplete directed high-amplitude support")
    print("Fixed .786 stage 47 gain 59/20, low raw", raw.upper(), "inherited", upper.upper(),
          "blended", negative.upper(), "726 priced, 2 analytic, 237 blended with 12 local caps",
          flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one support worker")
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"] != proof_pins():
        raise ValueError("Changed stage-47 proof sources")
    ctx.prec = 128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        replay(tape["record"], pool, args.workers)


if __name__ == "__main__":
    main()
