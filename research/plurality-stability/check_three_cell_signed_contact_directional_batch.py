"""Directed batch replay of complete shared-head subtrees on the three-quarter band."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_directional_subtree as subtree
import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_global import children


HERE = Path(__file__).parent
RECEIPT = HERE / "three_cell_signed_contact_directional_batch_verification.json.xz"
OLD_REFINEMENT = HERE / "three_cell_signed_contact_exact_head_frontier_delta.json"
SIGNED_CHAINS = HERE / "three_cell_signed_contact_signed_transfer_interpolation_verification.json.xz"
BAND = exact.BAND
OPEN = exact.frontier.UNRESOLVED


def overlaps(first, second):
    return first.startswith(second) or second.startswith(first)


def eligible_boxes():
    """Recover the original boxes and avoid every previously closed representative."""
    ctx.prec = signed.PRECISION
    subtree.FLOOR, subtree.BANK, subtree.PRIOR, boxes = exact.band_bounds()
    subtree.LOWER = exact.slope_value_floor()
    excluded = set()
    for entry in exact.frontier.load(OLD_REFINEMENT)["parents"]:
        if exact.is_closed(entry["trees"]["secant"]):
            excluded.add(entry["path"])
    for witness in signed.read_record(SIGNED_CHAINS)["witnesses"]:
        excluded.add(witness["path"])
    excluded.add(subtree.ROOT)
    return {path: box for path, box in boxes.items()
            if not exact.frontier.outside_wedge(box)
            and not any(overlaps(path, previous) for previous in excluded)}


def pins():
    return subtree.archive_pins() | {
        "previous": exact.digest(OLD_REFINEMENT),
        "signed_chains": exact.digest(SIGNED_CHAINS),
        "principal_subtree": exact.digest(subtree.RECEIPT),
    }


def setup_cones(workers):
    caps, grid, _, whiten, local, reference = signed.prepare(
        signed.read_record(signed.RECEIPT), workers)
    subtree.SETUP = grid, whiten, local, reference, caps


def prior_tree(spec):
    path, box, depth = spec
    tree = exact.build_tree(box, subtree.FLOOR, subtree.BANK, subtree.PRIOR,
                            subtree.LOWER, depth, "secant", ())
    return path, tree


def convert(tree):
    if type(tree) is list:
        return {"head_split": [tree[0], *(convert(t) for t in tree[1:])]}
    return {"open": "unattempted"} if tree == OPEN else {"cheap": tree}


def open_rank(path, tree, box):
    """Prioritize a small number of open descendants close to contact exclusion."""
    near = []
    for _, node, child, _ in subtree.visit_leaves(tree, box, BAND):
        if "open" not in node:
            continue
        bounded, sums = exact.contract(child)
        first, second = exact.weight_bounds(bounded, sums)
        right = BAND[1]
        near.append(2*right*first[1]+right**2*second[1]-subtree.LOWER)
    return len(near), max(near, default=Fraction(0)), sum(near), path


def replay_parent(path, box, tree):
    subtree.ROOT, subtree.ROOT_BOX = path, box
    result = subtree.replay_tree(tree)
    if result["open_paths"]:
        raise ValueError(f"{path} still has unresolved leaves")
    return result


def replay_job(job):
    path, box, tree = job
    return path, replay_parent(path, box, tree)


def build_proofs(boxes, options):
    already = {p for source in options.skip_covered for p in read_receipt(source)["trees"]}
    paths = [p for p in options.path or list(boxes) if p not in already]
    with ProcessPoolExecutor(max_workers=options.workers) as pool:
        cheap = dict(pool.map(prior_tree, ((p, boxes[p], options.cheap_depth) for p in paths),
                              chunksize=4))
    records = {p: convert(t) for p, t in cheap.items() if exact.is_closed(t)}
    remaining = [(p, convert(t)) for p, t in cheap.items() if p not in records]
    remaining.sort(key=lambda pair: open_rank(pair[0], pair[1], boxes[pair[0]]))
    candidates = remaining[:options.cone_parents]
    print(f"Cheap whole closures {len(records)}, selected conic parents {len(candidates)}",
          flush=True)
    tested = []
    if candidates:
        setup_cones(options.workers)
        jobs = [(p, index, box, interval) for p, tree in candidates
                for index, node, box, interval in subtree.visit_leaves(tree, boxes[p], BAND)
                if "open" in node]
        replacements = {p: {} for p, _ in candidates}
        with ProcessPoolExecutor(max_workers=options.workers) as pool:
            tasks = [(box, interval, (), options) for _, _, box, interval in jobs]
            for (p, index, _, _), node in zip(jobs, pool.map(subtree.finish_job, tasks), strict=True):
                replacements[p][index] = node
        for p, tree in candidates:
            assembled = subtree.set_nodes(tree, replacements[p])
            counts = Counter(next(iter(node)) for _, node, _, _ in
                             subtree.visit_leaves(assembled, boxes[p], BAND))
            closed = not counts["open"]
            if closed:
                records[p] = assembled
            tested.append({"path": p, "terminal": dict(counts), "closed": closed})
        print("Conic pilot terminal counts", json.dumps(tested, separators=(",", ":")), flush=True)
    return records, tested


def read_receipt(path):
    with lzma.open(path, "rt", encoding="utf-8") as file:
        return json.load(file)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--generate", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--path", action="append")
    parser.add_argument("--cheap-depth", type=int, default=5)
    parser.add_argument("--cone-parents", type=int, default=16)
    parser.add_argument("--psd-iterations", type=int, default=0)
    parser.add_argument("--head-depth", type=int, default=0)
    parser.add_argument("--rate-depth", type=int, default=2)
    parser.add_argument("--interpolate", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--skip-covered", action="append", type=Path, default=[],
                        help="skip the covered paths from these batch receipts during generation")
    parser.add_argument("--merge", action="append", type=Path, default=[],
                        help="combine previously generated batch receipts and replay the union")
    options = parser.parse_args()
    boxes = eligible_boxes()
    if options.merge and (options.verify or options.path):
        parser.error("Merge requires generation and does not take individual paths")
    if options.workers<1 or min(options.cheap_depth, options.cone_parents,
                                options.psd_iterations, options.head_depth, options.rate_depth)<0:
        parser.error("Use a positive worker count and nonnegative search budgets")
    if options.path and (len(options.path) != len(set(options.path))
                         or any(p not in boxes for p in options.path)):
        parser.error("Choose distinct eligible original representative boxes")
    header = dict(pins=pins(), band=list(map(str, BAND)))
    if options.merge:
        trees, tested = {}, []
        for source in options.merge:
            partial = read_receipt(source)
            if any(partial.get(k) != v for k, v in header.items()):
                raise ValueError(f"{source} has different band or input fingerprints")
            for path, tree in partial["trees"].items():
                trees.setdefault(path, tree)
            tested.extend(partial["probe"])
        receipt = dict(header, trees=trees, probe=tested)
    elif options.generate:
        trees, tested = build_proofs(boxes, options)
        receipt = dict(header, trees=trees, probe=tested)
    else:
        receipt = read_receipt(options.verify)
        if any(receipt.get(k) != v for k, v in header.items()):
            raise ValueError("Unexpected band or input receipt fingerprints")
        trees = receipt["trees"]
    if not trees or any(path not in boxes for path in trees):
        raise ValueError("Need distinct eligible whole representatives")
    if (options.verify or options.merge) and any(kind in ("cone", "chain", "empty")
                              for path, tree in trees.items()
                              for _, node, _, _ in subtree.visit_leaves(tree, boxes[path], BAND)
                              for kind in node):
        setup_cones(options.workers)
    jobs = ((path, boxes[path], tree) for path, tree in trees.items())
    with ProcessPoolExecutor(max_workers=options.workers) as pool:
        summaries = dict(pool.map(replay_job, jobs, chunksize=4))
    counts = Counter()
    for result in summaries.values():
        counts.update(result["counts"])
    if options.generate:
        receipt["summary"] = summaries
        with lzma.open(options.generate, "wt", encoding="utf-8", preset=6) as file:
            json.dump(receipt, file, sort_keys=True, separators=(",", ":"))
    elif receipt["summary"] != summaries:
        raise ValueError("Stored counts or margins disagree")
    print(json.dumps({"closed_representatives": len(summaries), "terminal": dict(counts)},
                     sort_keys=True))


if __name__ == "__main__":
    main()
