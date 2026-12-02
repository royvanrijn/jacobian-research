"""Replay centroid-coupled projected LP trees throughout [0.79, 0.91]."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_high_band_subtrees as high
import check_three_cell_signed_contact_signed_transfer as signed


RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_high_centroid_lp_verification.json.xz"
)
ARCHIVE = "broad"


def base():
    summary, boxes = high.band_context(ARCHIVE)
    old = next(profile for profile in centroid.load(high.RECEIPT)["profiles"]
               if profile["archive"] == ARCHIVE)
    previously_covered = set(old["trees"])
    header = {
        "band": list(map(str, exact.BAND)),
        "original_sha256": exact.digest(high.original_archive(ARCHIVE)),
        "earlier_overlay_sha256": exact.digest(high.RECEIPT),
    }
    return summary, boxes, previously_covered, header


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--assemble", type=Path)
    parser.add_argument("--input", type=Path, action="append", default=[])
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    if bool(args.input) != bool(args.assemble):
        parser.error("Use --input together with --assemble")
    ctx.prec = signed.PRECISION
    summary, boxes, previous, header = base()
    if args.verify:
        output = centroid.load(args.verify)
        if any(output.get(k) != v for k, v in header.items()):
            raise ValueError("Selected interval or original-root fingerprints changed")
    else:
        trees = {}
        for path in args.input:
            item = centroid.load(path)
            if item["band"] != header["band"]:
                raise ValueError("A proposal uses a different band")
            if trees.keys() & item["trees"].keys():
                raise ValueError("A parent occurs twice")
            trees.update(item["trees"])
        output = dict(header, trees=trees)
    trees = output["trees"]
    if not trees:
        raise ValueError("A receipt needs at least one closed parent")
    for path in trees:
        if path not in boxes or any(centroid.batch.overlaps(path, earlier) for earlier in previous):
            raise ValueError("Expected new original-root representatives")
        if signed.path_box(path) != boxes[path]:
            raise ValueError("Parent box differs from the original split path")
    centroid.line_bank()
    centroid.directions()
    tasks = [(p, boxes[p], t) for p, t in trees.items()]
    if args.workers == 1:
        results = dict(map(centroid.replay_job, tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = dict(pool.map(centroid.replay_job, tasks, chunksize=4))
    if args.verify and results != output["summary"]:
        raise ValueError("Stored counts do not match exact replay")
    if args.assemble:
        output["summary"] = results
        centroid.save(args.assemble, output)
    counts = Counter()
    for count in results.values():
        counts.update(count)
    remaining = summary["ordinary_d3_representatives"] - len(previous) - len(trees)
    print("New closed representatives", len(results), "terminals", dict(counts),
          "remaining before later overlays", remaining)


if __name__ == "__main__":
    main()
