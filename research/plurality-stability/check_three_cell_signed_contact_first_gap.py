"""Replay complete contact-exclusion subtrees in the first lower-gap band."""

import argparse
from fractions import Fraction
from pathlib import Path

import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_lower_gap_frontier as lower
import check_three_cell_signed_contact_lower_gap_refinement as refinement


RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_first_gap_verification.json.xz"
)
FIRST_BAND = (lower.BAND[0], Fraction(7, 10))
NARROW_BAND = (Fraction(4329, 6250), Fraction(139, 200))


def source_pins():
    return {
        path.name: centroid.exact.digest(path)
        for path in (lower.RECEIPT, refinement.RECEIPT)
    }


def open_boxes():
    base = centroid.load(lower.RECEIPT)
    _, root = lower.setup(base)
    previous = centroid.load(refinement.RECEIPT)["bands"][0]
    if tuple(map(Fraction, previous["interval"])) != FIRST_BAND:
        raise ValueError("The cited refinement does not cover the first band")
    closed = base["overlays"].keys() | previous["trees"].keys()
    return {path: box for path, box in root.items() if path not in closed}


def replay(record, workers):
    if record["source_sha256"] != source_pins():
        raise ValueError("The first-gap proof requires the pinned prior receipts")
    boxes = open_boxes()
    summaries = []
    covered = set()
    for entry, band in zip(record["bands"], (FIRST_BAND, NARROW_BAND), strict=True):
        if tuple(map(Fraction, entry["interval"])) != band:
            raise ValueError("Unexpected first-gap band")
        refinement.set_band(band, entry["supports"])
        counts = refinement.replay_overlays(boxes, entry["trees"], workers)
        if counts != entry["terminals"]:
            raise ValueError("The retained terminal counts did not replay")
        covered.update(entry["trees"])
        summaries.append({
            "interval": entry["interval"],
            "closed_representatives": len(covered),
            "open_representatives": len(boxes) - len(covered),
            "terminals": counts,
        })
    return {"previously_open": len(boxes), "bands": summaries}


def check_joint_overlap(record, summary):
    import check_three_cell_signed_contact_joint_flux as joint

    joint_record = centroid.load(joint.RECEIPT)
    joint_summary = joint.validate(joint_record)
    joint_paths = joint_record["trees"].keys()
    previous = set()
    for entry, band_summary in zip(record["bands"], summary["bands"], strict=True):
        previous.update(entry["trees"])
        band_summary["with_joint_open"] = summary["previously_open"] - len(previous | joint_paths)
    return joint_summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--with-joint", action="store_true")
    arguments = parser.parse_args()
    if arguments.workers < 1:
        parser.error("Choose at least one worker")
    record = centroid.load(arguments.verify)
    summary = replay(record, arguments.workers)
    if arguments.with_joint:
        summary["joint"] = check_joint_overlap(record, summary)
    print(summary)


if __name__ == "__main__":
    main()
