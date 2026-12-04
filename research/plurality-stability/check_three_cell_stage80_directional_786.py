"""Replay the complete residual-directional sine gain at .786 stage 80."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage47_hybrid_786 as stage47
import check_three_cell_stage72_directional_786 as stage72

GAIN = Q(67, 20)
CUT = Q(89, 1000)
F1 = Q(263141, 100000)
FLOOR = Q(51, 50)
DELTA = Q(1777, 2000)
RATE, RESERVE = stage72.RATE, stage72.RESERVE
RECEIPT = Path(__file__).with_name("three_cell_stage80_directional_786_verification.json.xz")
proof = stage72.proof
signed = stage72.signed
exact = stage72.ex


def proof_pins():
    path = Path(__file__)
    return stage72.proof_pins() | {
        Path(stage72.__file__).name: sha256(Path(stage72.__file__).read_bytes()).hexdigest(),
        path.name: sha256(path.read_bytes()).hexdigest(),
    }


def priced_chunk(job):
    with patch.multiple(stage47, GAIN=GAIN, CUT=CUT):
        return stage47.priced_chunk(job)


def signed_chunk(job):
    with patch.multiple(stage72, GAIN=GAIN, CUT=CUT, F1=F1, FLOOR=FLOOR, DELTA=DELTA):
        return stage72.signed_chunk(job)


def replay(tape, pool, workers):
    scope = (tape["rho"], tape["reserve"], tape["stage_index"], tape["gain"], tape["low_a"])
    if scope != (str(RATE), str(RESERVE), 80, str(GAIN), str(CUT)):
        raise ValueError("Changed exact stage-80 scope")
    if tape["full_metric_low"] != {"price": "3", "reserve": str(RESERVE),
                                   "panels": 1400, "bins": 128}:
        raise ValueError("Changed exact low branch")
    state = tape["stage"]
    priced, analytic, blended = tape["cover"]["passed"], tape["cover"]["rejected"], tape["blend_cover"]
    if (len(priced), len(analytic), len(blended), sum(row[-1] is not None for row in blended)) != (
            79, 0, 136, 136):
        raise ValueError("Changed stage-80 cover")
    proof.check_cover_partition([[row[0], row[1]] for row in priced] +
                                [[row[1], row[2]] for row in blended], analytic)
    g = stage72.full_resolvent(exact(RATE), state, arb(3), reserve=exact(RESERVE), panels=1400)
    raw = stage72.verify_low_amplitude(state, exact(CUT), GAIN, *g[:3], bins=128)
    if not raw < exact(Q(2817, 200000)):
        raise ValueError("The fixed raw bound changed")
    partition = stage47.later.partition
    price_jobs = [(state, tape["witness"], part) for part in partition(priced, workers)]
    blend_jobs = [(state, part) for part in partition(blended, workers)]
    upper = max(map(proof.a_row, pool.map(priced_chunk, price_jobs)))
    negative = max(map(proof.a_row, pool.map(signed_chunk, blend_jobs)))
    if not (upper < arb(9)/4 and negative < 0):
        raise ValueError("Incomplete directed high-amplitude support")
    print("Fixed .786 stage 80 gain 67/20, low raw", raw.upper(), "inherited", upper.upper(),
          "blended", negative.upper(), "79 priced, 136 directional with pointwise shape",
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
        raise ValueError("Changed stage-80 proof sources")
    ctx.prec = 128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        replay(tape["record"], pool, args.workers)


if __name__ == "__main__":
    main()
