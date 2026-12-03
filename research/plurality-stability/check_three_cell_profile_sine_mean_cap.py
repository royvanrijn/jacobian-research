"""Replay the coupled first sine estimate with a directed tilted mean cap."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import arb, ctx

import check_three_cell_profile_sine_coupled_interval as coupled
import prove_coupled_sine_floor as floor

RECEIPT = Path(__file__).with_name("three_cell_profile_sine_mean_cap_verification.json.xz")
TRIAL_GAINS = tuple(Fraction(n, 50) for n in range(169, 130, -1))
BREAKPOINT = (floor.MAXIMUM + floor.INTERCEPT) / floor.SLOPE


def supports(raw_upper, mean_upper, gain):
    """Check the closed-form bound on the same pair of capped moments."""
    if raw_upper == 0:
        return True
    b0 = arb.pi() / 2
    ell = arb(11) / 4 + floor.bound(gain)
    gap = arb(5) / 4 + floor.bound(gain) - b0**2
    if not (raw_upper > 0 and mean_upper >= 0 and gap > 0):
        return False

    for endpoint in (floor.LOWER, BREAKPOINT, floor.UPPER):
        c = floor.bound(endpoint)
        k = floor.bound(min(floor.MAXIMUM, floor.SLOPE*endpoint-floor.INTERCEPT))
        linear = b0*k
        if gap*mean_upper <= linear*raw_upper:
            penalty = -2*linear*mean_upper + gap*mean_upper**2/raw_upper
        else:
            penalty = -linear**2*raw_upper/gap
        lower = arb(3).sqrt()*c - ell - raw_upper*(c**2/3+k**2) + penalty
        if not lower > 0:
            return False
    return True


def hook(original, first_stage, activations):
    phase = coupled.interval.proof.phase
    retained = Fraction(0)
    index = -1

    def extracted(stage):
        nonlocal retained, index
        index += 1
        raw = arb(stage["mu_raw_profile_upper"]).upper()
        mean = arb(stage["mu_mean_upper"]).upper()
        if index >= first_stage:
            gain = max((q for r, q in floor.GAINS if raw <= floor.bound(r)),
                       default=Fraction(0))
            for q in TRIAL_GAINS:
                if q <= max(retained, gain):
                    break
                if supports(raw, mean, q):
                    gain = q
                    break
            if gain > retained:
                retained = gain
                activations.append([index, str(gain)])
        if not retained:
            return original(stage)
        mixed = phase.proof.mixed
        # The gain proved on the earlier adverse profile set remains valid.
        # It participates only in the existing maximum of PT8 alternatives.
        claim = (str(Fraction.from_float(stage["mu_raw_profile_upper"])), "1", str(retained))
        with patch.object(mixed, "CLAIMS", mixed.CLAIMS+(claim,)):
            return original(stage)

    return extracted


def proof_pins():
    path = Path(__file__)
    return coupled.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def replay_slab(record):
    phase = coupled.interval.proof.phase
    activations = []
    first_stage = record["first_mean_cap_stage"]
    if type(first_stage) is not int or first_stage < 0:
        raise ValueError("Invalid mean-cap start stage")
    with patch.object(phase, "extracted", hook(phase.extracted, first_stage, activations)):
        result = coupled.interval.replay_slab(record)
    if not activations or activations != record["mean_cap_activations"]:
        raise ValueError("The fixed record uses different mean-cap activations")
    return result | {"mean_cap_activations": activations}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    record = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if record["source_sha256"] != proof_pins():
        raise ValueError("Pinned proof files changed")
    if not record["slabs"] or record["coverage"] != coupled.interval.cover_intervals(record["slabs"]):
        raise ValueError("The proof slabs miss part of the declared coverage")
    ctx.prec = 128
    checked = floor.certify_pointwise()
    floor.certify_gains()
    coupled.interval.polynomial.polynomial.main()
    if args.workers == 1:
        results = list(map(replay_slab, record["slabs"]))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(replay_slab, record["slabs"]))
    print(json.dumps({"triangle_boxes": checked, "coverage": record["coverage"],
                      "results": results}, indent=2))


if __name__ == "__main__":
    main()
