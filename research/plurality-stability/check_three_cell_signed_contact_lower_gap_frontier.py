"""Replay the complete balanced right-contact cover on the lower gap."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_band_frontier as frontier
import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_global as point
import check_three_cell_signed_contact_spectral_export as spectral
from check_three_cell_signed_contact_lower_band_centroid_lp import monotone_floor
from check_three_cell_signed_contact_signed_transfer import path_id


BAND = (Fraction(1731, 2500), Fraction(749, 1000))
DEGREE = 48
RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_lower_gap_frontier_verification.json.xz"
)


def row_bank(records, band):
    if band != BAND:
        raise ValueError("This verifier certifies the retained lower-gap band only")
    ctx.prec = spectral.PRECISION
    rows = spectral.contact_rows(*band, DEGREE)
    bank = frontier.read_bank(records, rows, rows)
    # The additional support direction is exactly the endpoint head cut.
    rate = band[1]
    weight1, weight2 = 2 * rate, rate**2
    scale = weight1.denominator * weight2.denominator
    head_floor = monotone_floor(rate)
    bank.append((int(scale * weight1), int(scale * weight2),
                 False, scale * head_floor))
    return -rows[3][1], bank, head_floor


def setup(record):
    band = tuple(map(Fraction, record["interval"]))
    if record["root"] != point.encode(point.ROOT) or record["degree"] != DEGREE:
        raise ValueError("Unexpected original moment root or Hermite cutoff")
    floor, bank, head_floor = row_bank(record["supports"], band)
    summary, leaves = frontier.replay(record["tree"], floor, bank, None, True)
    if summary != record["root_summary"]:
        raise ValueError("Stored counts do not match exact original-root replay")
    boxes = {
        path_id(entry["path"]): tuple(tuple(map(Fraction, interval))
                                     for interval in entry["box"])
        for entry in leaves if entry["d3_representative"]
    }
    if len(boxes) != summary["ordinary_d3_representatives"]:
        raise ValueError("The original representative paths are not distinct")
    centroid.exact.BAND = centroid.subtree.BAND = band
    centroid.subtree.FLOOR = floor
    centroid.subtree.LOWER = head_floor
    centroid.subtree.BANK = bank
    centroid.line_bank()
    centroid.directions()
    return summary, boxes


def validate(record, workers):
    summary, boxes = setup(record)
    trees = record["overlays"]
    if not isinstance(trees, dict) or not set(trees) <= boxes.keys():
        raise ValueError("Each complete proof must cover an open original representative")
    jobs = ((path, boxes[path], proof) for path, proof in trees.items())
    if workers == 1:
        counts_by_parent = dict(map(centroid.replay_job, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            counts_by_parent = dict(pool.map(centroid.replay_job, jobs, chunksize=4))
    if counts_by_parent != record["overlay_summary"]:
        raise ValueError("Stored terminal counts do not match exact replay")
    terminals = Counter()
    for counts in counts_by_parent.values():
        terminals.update(counts)
    return {
        "interval": record["interval"],
        "original_root": summary,
        "closed_representatives": len(trees),
        "remaining_representatives": len(boxes) - len(trees),
        "terminals": dict(terminals),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    print(validate(centroid.load(args.verify), args.workers))


if __name__ == "__main__":
    main()
