"""Replay a factored three-dimensional refinement of a signed-contact receipt."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import ctx

from check_three_cell_signed_contact_global import (
    PRECISION, ROOT, centroid_entries, children, encode, moments, replay,
)
from three_cell_signed_contact_geometry import centroid_reason, quadratic_geometry_reason


HERE = Path(__file__).resolve().parent
PARENT = HERE / "three_cell_signed_contact_adaptive_verification.json"


def dyadic_mass(path):
    return Fraction(1, 2 ** len(path))


def projection_groups(parent, direct_prunes=()):
    if parent["settings"].get("regret_coordinates"):
        raise ValueError("This overlay expects the original centroid coordinates")
    grouped = Counter()
    removed = {tuple(map(tuple, row["path"])) for row in direct_prunes}
    for entry in parent["frontier"]:
        if tuple(map(tuple, entry["path"])) in removed:
            continue
        box = tuple(tuple(map(Fraction, interval)) for interval in entry["box"][:3])
        grouped[box] += dyadic_mass(entry["path"])
    return grouped


def quadratic_reason(box):
    return quadratic_geometry_reason(moments(box))


def direct_reason(box):
    return centroid_reason(*centroid_entries(box)) or quadratic_reason(box)


def direct_cover(parent):
    rows = []
    for item in parent["frontier"]:
        box = tuple(tuple(map(Fraction, interval)) for interval in item["box"])
        reason = direct_reason(box)
        if reason is not None:
            rows.append({"path": item["path"], "reason": reason})
    return rows


def axis_for(box):
    return max(range(3), key=lambda j: (box[j][1] - box[j][0]) / (ROOT[j][1] - ROOT[j][0]))


def refine(box, depth):
    prunes, frontier = [], []

    def step(local, path):
        reason = centroid_reason(*centroid_entries(local))
        if reason is not None:
            prunes.append((path, reason))
        elif len(path) == depth:
            frontier.append(path)
        else:
            for i, child in enumerate(children(local, axis_for(local))):
                step(child, path + str(i))

    step(box, "")
    return {"root": encode(box), "prunes": prunes, "frontier": frontier}


def decoded(box):
    return tuple(tuple(map(Fraction, interval)) for interval in box)


def parent_path(path):
    return tuple(map(tuple, path))


def projected_box(box, path):
    for side in path:
        box = children(box, axis_for(box))[int(side)]
    return box


def conditional_geometry(parent, groups, direct_prunes):
    """Check quadratic covariance after tightening the centroid projection."""
    removed = {parent_path(item["path"]) for item in direct_prunes}
    boxes = {decoded(g["root"]): {path: projected_box(decoded(g["root"]), path)
                                 for path in g["frontier"]} for g in groups}
    full_boxes = {}
    for item in parent["frontier"]:
        path = parent_path(item["path"])
        if path not in removed:
            box = decoded(item["box"])
            full_boxes[path] = box, boxes[box[:3]]
    return full_boxes


def conditional_cover(parent, groups, direct_prunes):
    prunes = []
    for path, (box, projected) in conditional_geometry(parent, groups, direct_prunes).items():
        masks = {}
        for i, child in enumerate(projected.values()):
            reason = quadratic_reason(child + box[3:])
            if reason is not None:
                masks[reason] = masks.get(reason, 0) | (1 << i)
        if masks:
            prunes.append({"path": path, "masks": {name: format(bits, "x") for name, bits in masks.items()}})
    return prunes


def conditional_items(item, projected):
    keys = tuple(projected)
    occupied = 0
    for reason, text in item["masks"].items():
        if (not isinstance(text, str) or not text or len(text) > (len(keys) + 3) // 4
                or text[0] == "0" or set(text) - set("0123456789abcdef")):
            raise ValueError("Invalid projected bit mask")
        bits = int(text, 16)
        if bits.bit_length() > len(keys) or occupied & bits:
            raise ValueError("Overlapping or out-of-range conditional proofs")
        occupied |= bits
        while bits:
            lowest = bits & -bits
            yield keys[lowest.bit_length() - 1], reason
            bits ^= lowest



def measure(groups, volume_weights, parent, direct_prunes, conditional_prunes):
    inherited = sum((dyadic_mass(x["path"]) for x in parent["prunes"]), Fraction(0))
    gains = Counter()
    removed = set()
    for item in direct_prunes:
        gains[item["reason"]] += dyadic_mass(item["path"])
        removed.add(tuple(map(tuple, item["path"])))
    final_open = 0
    parent_counts = Counter(
        tuple(tuple(map(Fraction, interval)) for interval in item["box"][:3])
        for item in parent["frontier"] if tuple(map(tuple, item["path"])) not in removed
    )
    for group in groups:
        root = tuple(tuple(map(Fraction, interval)) for interval in group["root"])
        for path, reason in group["prunes"]:
            gains[reason] += volume_weights[root] * dyadic_mass(path)
        final_open += parent_counts[root] * len(group["frontier"])
    conditional_count = 0
    targets = conditional_geometry(parent, groups, direct_prunes)
    for item in conditional_prunes:
        _, projection = targets[parent_path(item["path"])]
        for local, reason in conditional_items(item, projection):
            gains[reason] += dyadic_mass(item["path"]) * dyadic_mass(local)
            conditional_count += 1
    gain = sum(gains.values(), Fraction(0))
    assert 0 <= inherited + gain <= 1
    return {"conditional_prunes": conditional_count, "direct_prunes": len(direct_prunes), "projection_groups": len(groups),
            "projected_prunes": sum(len(x["prunes"]) for x in groups),
            "projected_frontier": sum(len(x["frontier"]) for x in groups),
            "factored_frontier": final_open - conditional_count,
            "inherited_excluded_volume": str(inherited),
            "new_excluded_volume": str(gain),
            "excluded_volume": str(inherited + gain),
            "new_excluded_by_reason": {key: str(value) for key, value in sorted(gains.items())}}


def generate(parent, data, depth):
    direct_prunes = direct_cover(parent)
    volume_weights = projection_groups(parent, direct_prunes)
    groups = [refine(box, depth) for box in sorted(volume_weights)]
    conditional_prunes = conditional_cover(parent, groups, direct_prunes)
    return {"parent_sha256": sha256(data).hexdigest(),
            "scope": "A projected centroid refinement of the parent right-contact cover",
            "depth": depth,
            "groups": groups, "direct_prunes": direct_prunes, "conditional_prunes": conditional_prunes,
            "summary": measure(groups, volume_weights, parent, direct_prunes, conditional_prunes)}


def check_group(group, box, depth):
    leaves = {}
    for path, reason in group["prunes"]:
        if path in leaves or not isinstance(reason, str):
            raise ValueError(f"Duplicate or invalid projected prune {path!r}")
        leaves[path] = reason
    for path in group["frontier"]:
        if path in leaves:
            raise ValueError(f"Duplicate projected frontier leaf {path!r}")
        leaves[path] = None
    if not leaves:
        raise ValueError("Missing projected tree")
    internal = set()
    for path in leaves:
        if len(path) > depth or set(path) - {"0", "1"}:
            raise ValueError(f"Invalid projected path {path!r}")
        for i in range(len(path)):
            if path[:i] in leaves:
                raise ValueError(f"Overlapping projected leaves at {path[:i]!r}")
            internal.add(path[:i])

    def step(local, path):
        if path in internal:
            for i, child in enumerate(children(local, axis_for(local))):
                step(child, path + str(i))
        elif path not in leaves:
            raise ValueError(f"Missing projected leaf {path!r}")
        elif leaves[path] is None:
            if len(path) != depth:
                raise ValueError(f"Frontier at wrong projected depth {path!r}")
        elif centroid_reason(*centroid_entries(local)) != leaves[path]:
            raise ValueError(f"Failed directed centroid replay at {path!r}")

    step(box, "")


def verify(parent, data, record):
    if record["parent_sha256"] != sha256(data).hexdigest():
        raise ValueError("Projected receipt does not refer to this parent")
    direct_prunes = record["direct_prunes"]
    allowed = {tuple(map(tuple, item["path"])): item["reason"] for item in direct_cover(parent)}
    used = set()
    for item in direct_prunes:
        path = tuple(map(tuple, item["path"]))
        if path in used or allowed.get(path) != item["reason"]:
            raise ValueError(f"Incorrect or duplicate direct prune at {path!r}")
        used.add(path)
    volume_weights = projection_groups(parent, direct_prunes)
    indexed = {}
    for group in record["groups"]:
        box = tuple(tuple(map(Fraction, interval)) for interval in group["root"])
        if box in indexed or box not in volume_weights or group["root"] != encode(box):
            raise ValueError("Incorrect or duplicate projected root")
        indexed[box] = group
    if set(indexed) != set(volume_weights):
        raise ValueError("Projected roots do not cover the parent frontier")
    depth = record["depth"]
    if type(depth) is not int or depth < 0:
        raise ValueError("Invalid projected depth")
    for box, group in indexed.items():
        check_group(group, box, depth)
    conditional_prunes = record["conditional_prunes"]
    targets = conditional_geometry(parent, record["groups"], direct_prunes)
    checked = set()
    for item in conditional_prunes:
        path = parent_path(item["path"])
        if path not in targets or path in checked or not item["masks"]:
            raise ValueError(f"Incorrect conditional parent {path!r}")
        checked.add(path)
        box, projected = targets[path]
        for local, reason in conditional_items(item, projected):
            if quadratic_reason(projected[local] + box[3:]) != reason:
                raise ValueError(f"Failed conditional covariance replay at {path!r}, {local!r}")
    summary = measure(record["groups"], volume_weights, parent, direct_prunes, conditional_prunes)
    if summary != record["summary"]:
        raise ValueError("Incorrect projected cover summary")
    return summary


def materialize(parent, record):
    """Expand a checked overlay into a resume-compatible full receipt."""
    groups = {decoded(g["root"]): g for g in record["groups"]}
    direct = {parent_path(x["path"]): x["reason"] for x in record["direct_prunes"]}
    conditional = {parent_path(x["path"]): x for x in record["conditional_prunes"]}
    prunes = list(parent["prunes"])
    frontier = []

    def lift(path, box, local):
        for side in map(int, local):
            axis = axis_for(box[:3])
            path += ((axis, side),)
            box = children(box, axis)[side]
        return path, box

    def prune(path, reason, mode):
        prunes.append({"path": path, "reason": reason, "geometry": mode, "witness": None})

    for item in parent["frontier"]:
        path, box = parent_path(item["path"]), decoded(item["box"])
        if path in direct:
            prune(path, direct[path], "direct")
            continue
        group = groups[box[:3]]
        local_prunes = (dict(conditional_items(conditional[path], group["frontier"]))
                        if path in conditional else {})
        for local, reason in group["prunes"]:
            leaf, _ = lift(path, box, local)
            prune(leaf, reason, "centroid")
        for local in group["frontier"]:
            leaf, child = lift(path, box, local)
            if local in local_prunes:
                prune(leaf, local_prunes[local], "quadratic")
            else:
                frontier.append({"path": leaf, "box": encode(child)})
    assert len(frontier) == record["summary"]["factored_frontier"]
    return dict(parent, prunes=prunes, frontier=frontier,
                status="incomplete" if frontier else "excluded")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, default=PARENT)
    parser.add_argument("--depth", type=int, default=9)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--materialize", type=Path,
                        help="write the checked overlay as a full receipt for resuming")
    args = parser.parse_args()
    if args.depth < 0:
        parser.error("--depth must be nonnegative")
    ctx.prec = PRECISION
    data = args.parent.read_bytes()
    parent = json.loads(data)
    replay(parent)
    if parent["settings"].get("regret_coordinates"):
        parser.error("The parent must use the original centroid coordinates")
    if args.verify is not None:
        record = json.loads(args.verify.read_bytes())
        summary = verify(parent, data, record)
    else:
        record = generate(parent, data, args.depth)
        if args.output is not None:
            args.output.write_text(json.dumps(record, separators=(",", ":")) + "\n")
        summary = record["summary"]
    if args.materialize is not None:
        full = materialize(parent, record)
        args.materialize.write_text(json.dumps(full, separators=(",", ":")) + "\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
