"""Replay a fixed balanced three-cell comparison at correlation 39/50."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, contextmanager
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import ctx

import check_three_cell_profile_sine_larger_reserve as larger_reserve
import check_three_cell_profile_sine_mean_cap as mean_cap
import check_three_cell_tilted_resolvent_sine as resolvent
import three_cell_sine_tilted_resolvent

RECEIPT = Path(__file__).with_name("three_cell_profile_sine_78_singleton_verification.json.xz")
RATE = Fraction(39, 50)
RESERVES = (Fraction(1, 100000), Fraction(1, 400))
interval = mean_cap.coupled.interval


def proof_pins():
    sources = (Path(__file__), Path(resolvent.__file__),
               Path(three_cell_sine_tilted_resolvent.__file__))
    return larger_reserve.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in sources}


def support_chunk(job):
    stage, tape, offset = job
    ctx.prec = 128
    # The parent validates the entire exact cover before giving each worker
    # its subset of priced leaves. The local inequalities still use the full
    # stage and its original coefficient and low-amplitude hypotheses.
    with patch.object(interval.proof, "check_cover_partition", lambda *args: None):
        result = resolvent._check(interval.proof.exact(RATE), stage, tape)
    return result[0], [offset+i for i in result[3]]


def check_parallel(pool, workers, rate, stage, tape):
    # The archive declares exact rational endpoints before any stage is replayed.
    # The live ball and the worker enclosure may use different active precisions.
    if not rate.overlaps(interval.proof.exact(RATE)):
        raise ValueError("The fixed-rate support used an incompatible correlation")
    priced, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
    interval.proof.check_cover_partition(priced, analytic)
    if not priced:
        return resolvent._check(rate, stage, tape)
    step = (len(priced)+workers-1)//workers
    jobs = [(stage, tape | {"cover": {"passed": priced[i:i+step],
                                     "rejected": analytic if i==0 else []}}, i)
            for i in range(0, len(priced), step)]
    pieces = list(pool.map(support_chunk, jobs))
    return max(piece[0] for piece in pieces), len(priced), len(analytic), [
        i for _, indices in pieces for i in indices
    ]


@contextmanager
def stage_limit(limit):
    from check_three_cell_ellipsoidal_priced_phase import exact

    shifted = exact.shifted
    scope = exact.base.rescale(shifted.certify_slab, "<fixed late-stage domain>", {
        'patch.object(base.cc10,"MAX_STAGES",120)':
            f'patch.object(base.cc10,"MAX_STAGES",{limit})',
    })

    def updated(*args, **kwargs):
        scope.__globals__.update(vars(shifted))
        return scope(*args, **kwargs)

    with patch.object(shifted, "certify_slab", updated):
        yield


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    if args.workers < 1:
        raise ValueError("At least one support worker is required")
    data = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if data["source_sha256"] != proof_pins():
        raise ValueError("Pinned proof files changed")
    reserve = Fraction(data["adverse_reserve"])
    if reserve not in RESERVES:
        raise ValueError("Unrecognized relative reserve")
    record = data["record"]
    if tuple(map(Fraction, record["comparison"]["rho"])) != (RATE, RATE):
        raise ValueError("The receipt covers a different correlation")
    stages = record["comparison"]["stages"]
    if not 0 < len(stages) < 200:
        raise ValueError("The fixed comparison requires at most 199 updates")
    ctx.prec = 128
    floor = mean_cap.floor
    count = floor.certify_pointwise()
    floor.certify_gains()
    interval.polynomial.polynomial.main()
    with ExitStack() as context:
        pool = context.enter_context(ProcessPoolExecutor(max_workers=args.workers))
        context.enter_context(stage_limit(len(stages)+1))
        if reserve == RESERVES[1]:
            context.enter_context(patch.object(larger_reserve, "RESERVE", reserve))
            context.enter_context(larger_reserve.relative_reserve())
        def check_state(rate, stage, tape):
            return check_parallel(pool, args.workers, rate, stage, tape)
        context.enter_context(patch.object(interval, "check_state", check_state))
        result = mean_cap.replay_slab(record)
    print(json.dumps({"triangle_boxes": count, "singleton": str(RATE),
                      "adverse_reserve": str(reserve), "result": result}, indent=2))


if __name__ == "__main__":
    main()
