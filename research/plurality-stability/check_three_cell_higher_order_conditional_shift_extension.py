"""Replay the adjacent directed CC10 extension beyond 1731/2500."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import check_three_cell_higher_order_conditional_shift as cc10


HERE = Path(__file__).parent
PRIOR = HERE / "three_cell_higher_order_conditional_shift_verification.json"
RECEIPT = HERE / "three_cell_higher_order_conditional_shift_extension_verification.json"


def pins():
    sources = cc10.shifted.source_hashes()
    checker = Path(cc10.__file__)
    sources[checker.name] = sha256(checker.read_bytes()).hexdigest()
    sources[PRIOR.name] = sha256(PRIOR.read_bytes()).hexdigest()
    return sources


def replay(endpoints, workers):
    band = cc10.BANDS[-1]
    if (len(endpoints) < 2 or endpoints[0] != band.stop or
            any(not left < right < 1 for left, right in zip(endpoints, endpoints[1:]))):
        raise ValueError("The rational slabs must tile an interval adjacent to the retained CC10 cover")
    jobs = [(left, right, band) for left, right in zip(endpoints, endpoints[1:])]
    if workers == 1:
        cc10.initialize(band)
        slabs = list(map(cc10.certify_slab, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=cc10.initialize,
                                 initargs=(band,)) as pool:
            slabs = list(pool.map(cc10.certify_slab, jobs))
    return {
        "source_sha256": pins(),
        "interval": [str(endpoints[0]), str(endpoints[-1])],
        "parameters": {
            "mode_order": band.mode_order,
            "norm_cap": str(cc10.NORM_CAP),
            "row_order": cc10.ROW_ORDER,
            "precision_bits": cc10.PRECISION,
        },
        "slabs": slabs,
        "max_norm_upper": max(slab["total_upper"] for slab in slabs),
    }


def validate(record, workers):
    if record["source_sha256"] != pins():
        raise ValueError("Pinned CC10 proof sources or prior receipt have changed")
    intervals = [tuple(map(Fraction, slab["rho"])) for slab in record["slabs"]]
    if not intervals or any(a[1] != b[0] for a, b in zip(intervals, intervals[1:])):
        raise ValueError("The proof slabs must adjoin exactly")
    checked = replay([intervals[0][0], *(right for _, right in intervals)], workers)
    if record != checked:
        raise ValueError("The directed CC10 replay does not match the retained extension")
    return {
        "interval": checked["interval"],
        "slabs": len(checked["slabs"]),
        "max_norm_upper": checked["max_norm_upper"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    print(validate(json.loads(args.verify.read_text(encoding="utf-8")), args.workers))


if __name__ == "__main__":
    main()
