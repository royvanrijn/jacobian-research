"""Replay closed shared-head subtrees attached to independent higher-band roots."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_band_frontier as frontier
import check_three_cell_signed_contact_directional_subtree as subtree
import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
import check_three_cell_signed_contact_spectral_export as spectral


HERE = Path(__file__).parent
RECEIPT = HERE / "three_cell_signed_contact_high_band_subtrees_verification.json.xz"
ARCHIVES = {
    "broad": ("79/100", "91/100"),
    "85": ("849/1000", "851/1000"),
    "90": ("1799/2000", "1801/2000"),
}


def original_archive(name):
    return HERE / f"three_cell_signed_contact_band_frontier_{name}_verification.json.xz"


def band_context(name):
    interval = tuple(map(Fraction, ARCHIVES[name]))
    source = original_archive(name)
    record = frontier.load(source)
    if tuple(map(Fraction, record["interval"])) != interval:
        raise ValueError("Unexpected original-root correlation interval")
    summary, entries = signed.original_frontier(source, interval)
    base = spectral.contact_rows(*interval, record["degree"])
    anchored = spectral.contact_rows(*interval, record["degree"],
                                     tuple(map(Fraction, record["upper_anchors"])))
    subtree.BAND = exact.BAND = interval
    subtree.FLOOR = -base[3][1]
    subtree.BANK = [row for row in frontier.read_bank(record["supports"], base, anchored)
                    if not row[2]]
    subtree.LOWER = exact.slope_value_floor()
    boxes = {p: signed.box_of(entry) for p, entry in entries.items() if entry["d3_representative"]}
    return summary, boxes


def replay_one(task):
    path, tree, box = task
    if signed.path_box(path) != box:
        raise ValueError("Retained parent is not its exact original-root box")
    subtree.ROOT, subtree.ROOT_BOX = path, box
    result = subtree.replay_tree(tree)
    if result["open_paths"]:
        raise ValueError("A retained high-band parent is not fully covered")
    return result


def needs_cones(tree):
    action, content = next(iter(tree.items()))
    if action in ("head_split", "contract_split"):
        return any(needs_cones(child) for child in content[1:])
    if action == "rate_split":
        return any(needs_cones(child) for child in content)
    return action in ("cone", "chain", "empty")


def replay(profile, workers):
    name = profile["archive"]
    summary, boxes = band_context(name)
    if profile["root_sha256"] != exact.digest(original_archive(name)):
        raise ValueError("The high-band replay uses a different original-root archive")
    if profile["band"] != list(ARCHIVES[name]):
        raise ValueError("The receipt changes the original-root correlation interval")
    parents = profile["trees"]
    if not parents or any(path not in boxes for path in parents):
        raise ValueError("Expected distinct original-root representative boxes")
    if not hasattr(subtree, "SETUP") and any(needs_cones(tree) for tree in parents.values()):
        caps, grid, _, whiten, local, reference = signed.prepare(signed.read_record(signed.RECEIPT), workers)
        subtree.SETUP = grid, whiten, local, reference, caps
    tasks = [(path, tree, boxes[path]) for path, tree in parents.items()]
    if workers == 1:
        results = list(map(replay_one, tasks))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(replay_one, tasks))
    counts = Counter()
    for result in results:
        counts.update(result["counts"])
    if counts != profile["counts"]:
        raise ValueError("Retained proof counts disagree with directed replay")
    return summary, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.workers <= 0:
        parser.error("Choose at least one worker")
    ctx.prec = signed.PRECISION
    record = frontier.load(args.verify)
    if record["point_sha256"] != exact.digest(signed.RECEIPT):
        raise ValueError("The higher-band rays need the pinned frozen spatial input")
    names = [entry["archive"] for entry in record["profiles"]]
    if not names or len(set(names)) != len(names) or any(name not in ARCHIVES for name in names):
        raise ValueError("Choose distinct retained higher-band archives")
    broad = next((set(p["trees"]) for p in record["profiles"] if p["archive"] == "broad"), set())
    broad_shape = None if not broad else frontier.load(original_archive("broad"))["tree"]
    for entry in record["profiles"]:
        summary, counts = replay(entry, args.workers)
        name = entry["archive"]
        paths = set(entry["trees"])
        if broad and name != "broad":
            if frontier.load(original_archive(name))["tree"] != broad_shape:
                raise ValueError("Cannot merge higher-band roots with different splits")
            paths |= broad
        print(name, "terminals", dict(counts), "covered representatives", len(paths),
              "remaining before other overlays", summary["ordinary_d3_representatives"]-len(paths))


if __name__ == "__main__":
    main()
