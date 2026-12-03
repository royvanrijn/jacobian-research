#!/usr/bin/env python3
"""Replay the corrected relative reserve 1/500 at 31/40."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_profile_sine_78_singleton as singleton
import check_three_cell_profile_sine_larger_reserve as reserve
from check_three_cell_full_tilted_residual_metric import verify_low_amplitude
from three_cell_sine_full_resolvent import full_resolvent
import check_three_cell_full_tilted_residual_metric as low
import three_cell_sine_full_resolvent as metric
import check_three_cell_signed_spectral_sine_support as signed


RATE = Fraction(31, 40)
RESERVE = Fraction(1, 500)
interval = singleton.interval
proof = interval.proof
mean_cap = singleton.mean_cap
RECEIPT = Path(__file__).with_name("three_cell_finite_strong_775_verification.json.xz")


def proof_pins():
    sources = (Path(__file__), Path(low.__file__), Path(metric.__file__),
               Path(singleton.__file__), Path(signed.__file__))
    return singleton.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


REPLAY_SLAB = proof.phase.base.rescale(interval.replay_slab, "<repaired full singleton support>", {
    "            captured[\x22bank\x22]=dict(":
        "            captured[\x22spectrum\x22]=dict(mode_weights=[ep(r*r) for r in roots],tail=ep(tail),\n"
        "                       tt=list(map(ep,tt)),uu=list(map(ep,uu)),ww=ep(ww),\n"
        "                       image=[ep(image[j,0]) for j in range(len(roots))])\n"
        "            captured[\x22bank\x22]=dict(",
    "            if state!=support[\x22stage\x22]:":
        "            if 'spectral_price' in support:\n"
        "                state['spectrum']=captured['spectrum']\n"
        "            if state!=support[\x22stage\x22]:",
})


def high_chunk(job):
    stage, tape, leaves, offset = job
    ctx.prec = 128
    rate = proof.exact(RATE)
    gain = proof.exact(tape["gain"])
    cutoff = Fraction(tape["low_a"])
    upper = Fraction(stage["amplitude_bound"])
    quadratures = {}
    refinements = []
    worst = arb(0)
    for index, (encoded, multipliers) in enumerate(leaves, start=offset):
        with_windows = len(multipliers) == 12
        if not (with_windows or len(multipliers) == 7) or not all(type(value) is int for value in multipliers):
            raise ValueError(f"Invalid dyadic price in leaf {index}")
        if with_windows and multipliers[7] != 0:
            raise ValueError("This full-metric singleton replay allows a zero signed field")
        box = proof.decode_box(encoded)
        if not with_windows:
            box[3] = tuple(cutoff+a*(upper-cutoff) for a in box[3])
            box[4] = tuple(proof.exact(angle)*arb.pi()/3 for angle in box[4])
        prices = [arb(value)/(1<<27) for value in multipliers]
        for panels, grid in ((460, 56), (900, 110), (1900, 235)):
            key = (panels, grid, with_windows)
            if key not in quadratures:
                if with_windows:
                    zero = ([arb(0)]*3, arb(0), [[arb(0)]]*3)
                    quadratures[key] = signed.SignedFieldOracle(stage, rate, panels, grid, zero)
                else:
                    quadratures[key] = proof.SupportOracle(stage, rate, panels, grid)
            if with_windows:
                with patch.multiple(signed, GAIN=Fraction(tape["gain"]), CUT=cutoff):
                    value = signed.box_upper(quadratures[key], stage, box, prices)
            else:
                value, _ = proof.check_box(quadratures[key], stage, box, prices, gain)
            if value < arb(9)/4:
                if panels != 460:
                    refinements.append(index)
                break
        else:
            raise ValueError(f"Unverified full-metric priced leaf {index}: {value}")
        worst = max(worst, value.upper())
    return float(worst), refinements


def check_full(pool, workers, stage, tape):
    original_precision = ctx.prec
    try:
        ctx.prec = 128
        gain = Fraction(tape["gain"])
        cutoff = proof.exact(tape["low_a"])
        if not 0 < cutoff < proof.exact(stage["amplitude_bound"]):
            raise ValueError("Invalid full-metric amplitude cutoff")
        ellipse = full_resolvent(proof.exact(RATE), stage, proof.exact(tape["spectral_price"]),
                                 reserve=proof.exact(RESERVE))
        verify_low_amplitude(stage, cutoff, gain, *ellipse[:3])
        priced, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
        proof.check_cover_partition(priced, analytic)
        if not 9*(arb(3).sqrt()/2-arb.pi()/6)>3:
            raise ValueError("The centered sine tangent lacks the required curvature")
        for encoded in analytic:
            box = proof.decode_box(encoded)
            lo = [a for a, _ in box[:3]]
            hi = [b for _, b in box[:3]]
            raw = min(
                proof.exact(stage["mu_raw_profile_upper"]).upper(),
                proof.exact(Fraction(2, 3)-sum(lo)/4).upper(),
                proof.exact(Fraction(2, 3)-max(lo)/2).upper(),
                ((3*arb(3).sqrt()/2-proof.exact(sum(lo)))/3).upper(),
            )
            if not (raw < 0 or proof.exact(sum(v*v for v in hi))
                    +(arb(11)/4+proof.exact(gain))*raw < arb(9)/4):
                raise ValueError("Unverified full-metric analytic box")
        step = (len(priced)+workers-1)//workers
        jobs = [(stage, tape, priced[i:i+step], i) for i in range(0, len(priced), step)]
        result = list(pool.map(high_chunk, jobs))
    finally:
        ctx.prec = original_precision
    return max(upper for upper, _ in result), len(priced), len(analytic), [
        i for _, refinements in result for i in refinements
    ]


def ordinary_chunk(job):
    stage, tape, offset = job
    ctx.prec = 128
    # The full partition has already been checked before distribution.
    with patch.object(proof, "check_cover_partition", lambda *args: None):
        result = singleton.resolvent._check(proof.exact(RATE), stage, tape)
    return result[0], [offset+i for i in result[3]]


def check_ordinary(pool, workers, stage, tape):
    priced, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
    proof.check_cover_partition(priced, analytic)
    if not priced:
        return singleton.resolvent._check(proof.exact(RATE), stage, tape)
    step = (len(priced)+workers-1)//workers
    jobs = [
        (stage, tape | {"cover": {"passed": priced[i:i+step],
                                  "rejected": analytic if i==0 else []}}, i)
        for i in range(0, len(priced), step)
    ]
    pieces = list(pool.map(ordinary_chunk, jobs))
    return max(piece[0] for piece in pieces), len(priced), len(analytic), [
        i for _, indices in pieces for i in indices
    ]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    if args.workers < 1:
        raise ValueError("The replay needs at least one support worker")
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"] != proof_pins() or Fraction(tape["adverse_reserve"]) != RESERVE:
        raise ValueError("The replay sources or reserve differ from the fixed inputs")
    record = tape["record"]
    if tuple(map(Fraction, record["comparison"]["rho"])) != (RATE, RATE):
        raise ValueError("The record uses a different singleton")
    stages = record["comparison"]["stages"]
    if not 0 < len(stages) < 200:
        raise ValueError("Invalid number of fixed modal updates")
    ctx.prec = 128
    triangle = mean_cap.floor.certify_pointwise()
    mean_cap.floor.certify_gains()
    interval.polynomial.polynomial.main()
    with ExitStack() as context:
        pool = context.enter_context(ProcessPoolExecutor(max_workers=args.workers))
        context.enter_context(singleton.stage_limit(len(stages)+1))
        context.enter_context(patch.object(reserve, "RESERVE", RESERVE))
        context.enter_context(reserve.relative_reserve())

        def check_state(rate, stage, support):
            if "spectral_price" in support:
                if not rate.overlaps(proof.exact(RATE)):
                    raise ValueError("The full-metric branch used a different singleton")
                return check_full(pool, args.workers, stage, support)
            if not rate.overlaps(proof.exact(RATE)):
                raise ValueError("The support used a different singleton")
            return check_ordinary(pool, args.workers, stage, support)

        REPLAY_SLAB.__globals__["check_state"] = check_state
        context.enter_context(patch.object(interval, "replay_slab", REPLAY_SLAB))
        result = mean_cap.replay_slab(record)
    print(json.dumps({"triangle_boxes": triangle, "singleton": str(RATE),
                      "adverse_reserve": str(RESERVE), "result": result}, indent=2))


if __name__ == "__main__":
    main()
