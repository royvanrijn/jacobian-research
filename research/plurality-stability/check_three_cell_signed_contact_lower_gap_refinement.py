"""Replay directed subband overlays on the retained lower-gap root."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_lower_gap_frontier as lower


RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_lower_gap_refinement_verification.json.xz"
)
PREFIX_RIGHT = (Fraction(7, 10), Fraction(71, 100), Fraction(73, 100))


def set_band(band, supports):
    left, right = band
    if not lower.BAND[0] <= left < right <= lower.BAND[1]:
        raise ValueError("An overlay must lie inside the starting lower-gap band")
    rows = lower.spectral.contact_rows(left, right, lower.DEGREE)
    centroid.subtree.BANK = lower.frontier.read_bank(supports, rows, rows)
    centroid.subtree.FLOOR = -rows[3][1]
    centroid.subtree.LOWER = lower.monotone_floor(right)
    centroid.exact.BAND = centroid.subtree.BAND = band


def replay_overlays(boxes, overlays, workers):
    if not isinstance(overlays, dict) or not set(overlays) <= boxes.keys():
        raise ValueError("Each witness must cover a distinct open representative")
    jobs = ((path, boxes[path], proof) for path, proof in overlays.items())
    if workers == 1:
        counts_by_parent = map(centroid.replay_job, jobs)
        return collect(counts_by_parent)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return collect(pool.map(centroid.replay_job, jobs, chunksize=4))


def collect(counts_by_parent):
    terminals = Counter()
    for _, counts in counts_by_parent:
        terminals.update(counts)
    return dict(terminals)


def validate(record, workers):
    if record["parent_sha256"] != centroid.exact.digest(lower.RECEIPT):
        raise ValueError("The refinement requires the pinned lower-gap receipt")
    base = centroid.load(lower.RECEIPT)
    _, boxes = lower.setup(base)
    boxes = {path: box for path, box in boxes.items() if path not in base["overlays"]}
    a, b, c = PREFIX_RIGHT
    expected_bands = ((lower.BAND[0], a), (lower.BAND[0], b), (b, c))
    checked = []
    previous_paths = boxes.keys()
    for overlay, expected in zip(record["bands"], expected_bands, strict=True):
        band = tuple(map(Fraction, overlay["interval"]))
        if band != expected:
            raise ValueError("Unexpected overlap or gap in the prefix comparison bands")
        paths = overlay["trees"].keys()
        if not paths <= previous_paths:
            raise ValueError("Adjacent overlay paths do not extend the preceding closures")
        previous_paths = paths
        set_band(band, overlay["supports"])
        terminals = replay_overlays(boxes, overlay["trees"], workers)
        if terminals != overlay["terminals"]:
            raise ValueError("The stored exact terminal counts did not replay")
        checked.append({
            "interval": overlay["interval"],
            "closed_representatives": len(overlay["trees"]),
            "remaining_representatives": len(boxes) - len(overlay["trees"]),
            "terminals": terminals,
        })
    return {
        "base_open_representatives": len(boxes),
        "bands": checked,
        "closed_over_full_prefix": {
            "interval": [str(lower.BAND[0]), str(c)],
            "closed_representatives": len(previous_paths),
            "remaining_representatives": len(boxes) - len(previous_paths),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    print(validate(centroid.load(args.verify), args.workers))


if __name__ == "__main__":
    main()
