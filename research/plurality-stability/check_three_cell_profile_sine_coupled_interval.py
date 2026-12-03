"""Replay adjoining profile-sensitive slabs with the coupled sine floor."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import arb,ctx
import check_three_cell_profile_sine_interval as interval
import prove_coupled_sine_floor as floor

RECEIPT=Path(__file__).with_name("three_cell_profile_sine_coupled_interval_verification.json.xz")


def proof_pins():
    paths=(Path(__file__),Path(floor.__file__))
    return interval.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_slab(record):
    phase=interval.proof.phase
    original=phase.extracted
    retained=Fraction(0)
    index=-1
    activations=[]

    def extracted(stage):
        nonlocal retained,index
        index+=1
        raw=arb(stage["mu_raw_profile_upper"]).upper()
        q=max((gain for upper,gain in floor.GAINS if raw<=floor.bound(upper)),default=Fraction(0))
        if q>retained:
            retained=q
            activations.append([index,str(q)])
        if not retained:
            return original(stage)
        mixed=phase.proof.mixed
        # The candidate set only shrinks along the conditional comparison.
        # The gain is an additional lower bound for the already allocated PT8 term.
        claim=(str(Fraction.from_float(stage["mu_raw_profile_upper"])),"1",str(retained))
        with patch.object(mixed,"CLAIMS",mixed.CLAIMS+(claim,)):
            return original(stage)

    with patch.object(phase,"extracted",extracted):
        result=interval.replay_slab(record)
    if not activations or activations!=record["coupled_floor_stages"]:
        raise ValueError("The fixed record uses different coupled-floor activation stages")
    return result | {"coupled_floor_stages":activations}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    record=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if record["source_sha256"]!=proof_pins():
        raise ValueError("Pinned proof files changed")
    if not record["slabs"] or record["coverage"]!=interval.cover_intervals(record["slabs"]):
        raise ValueError("The proof slabs miss part of the declared coverage")
    ctx.prec=128
    checked=floor.certify_pointwise()
    floor.certify_gains()
    interval.polynomial.polynomial.main()
    if args.workers==1:
        result=list(map(replay_slab,record["slabs"]))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            result=list(pool.map(replay_slab,record["slabs"]))
    print(json.dumps({"triangle_boxes":checked,"coverage":record["coverage"],"results":result},indent=2))


if __name__=="__main__":
    main()
