"""Matched numerical PSD direction tests, with optional exact point-ray replay."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_directional_head as directional
import check_three_cell_signed_contact_signed_transfer as signed
import three_cell_signed_contact_shared_head as shared
import three_cell_signed_contact_winner_transport as transport


RECEIPT = Path(__file__).with_name("three_cell_signed_contact_directional_head_experiment.json.xz")
# The earlier geometry-only midpoint cone left these five children open.
GEOMETRY_OPEN = ("40608030", "40608130", "40618030", "40618130", "41608030")
OTHER = shared.ORIGINAL_LEAVES[1]


def prepare(workers):
    global SETUP
    ctx.prec = signed.PRECISION
    caps, grid, _, whiten, local, reference = signed.prepare(signed.read_record(signed.RECEIPT), workers)
    SETUP = grid, whiten, local, reference, caps


def frame(lift):
    return tuple((c-r, c+r) for c, r in zip(lift.centers, lift.radii, strict=True))


def positive_directions(problem, directions, ray):
    start = len(problem.equalities)+len(problem.inequalities)-len(directions)
    return [i for i in range(len(directions)) if ray[start+i] > 0]


def probe(spec):
    (path, tightened), seeds = spec
    box = signed.path_box(path)
    try:
        problem, lift = directional.assemble(
            box, SETUP, transport.RHO, transport.BAND, tighten=tightened)
    except ValueError as exc:
        if str(exc) != "Empty contracted head":
            raise
        return dict(path=path, tightened=tightened, status="Empty contracted head")
    target = frame(lift)
    initial = [directional.transfer_direction(v, source, target) for source, v in seeds]
    result = directional.search(problem, lift, initial=initial, iterations=0 if seeds else 9)
    ray = result.pop("ray")
    case = dict(path=path, tightened=tightened, frame=[[str(a), str(b)] for a, b in target], **result)
    if ray is not None:
        point = (transport.RHO, transport.RHO)
        value = signed.parametric_bound(problem, box, point, transport.DEGREE, ray)
        case["point_bound"] = value.str(17)
        if value < 0:
            active = positive_directions(problem, result["directions"], ray)
            if active:
                case["positive"] = active
                case["ray"] = ray
    return case


def specs():
    paths = [(transport.SURVIVOR+p, False) for p in GEOMETRY_OPEN]
    paths.extend((p, True) for p in shared.full_branch(OTHER, transport.RHO, 3))
    paths.extend((p, False) for p in shared.ORIGINAL_LEAVES)
    return paths


def bank_for(result):
    point_paths = []
    for case in result:
        if "frame" not in case:
            continue
        source = tuple(tuple(map(Fraction, x)) for x in case["frame"])
        active = case.get("positive", ())
        if active:
            point_paths.extend((case["path"], source, case["directions"][i]) for i in active)
        elif case.get("directions"):
            point_paths.extend((case["path"], source, v) for v in case["directions"][:3])
    return point_paths


def run(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        cases = list(pool.map(probe, ((spec, ()) for spec in specs())))
        bank = bank_for(cases)
        reuse_specs = []
        for case in cases:
            if case.get("solver_statuses", [None])[0] not in transport.FEASIBLE:
                continue
            path = case["path"]
            seeds = [(source, v) for name, source, v in bank if name != path][:8]
            if seeds:
                reuse_specs.append(((path, case["tightened"]), seeds))
        return cases, list(pool.map(probe, reuse_specs))


def verify(cases):
    count = 0
    for case in cases:
        if "ray" not in case:
            continue
        box = signed.path_box(case["path"])
        point = (transport.RHO, transport.RHO)
        problem, lift = directional.assemble(
            box, SETUP, transport.RHO, transport.BAND, tighten=case["tightened"])
        directional.add_directions(lift, case["directions"])
        active = positive_directions(problem, case["directions"], case["ray"])
        upper = signed.parametric_bound(problem, box, point, transport.DEGREE, case["ray"])
        if not active or active != case["positive"] or not upper < 0:
            raise ValueError("A retained positive-direction point ray does not replay")
        count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generate", type=Path)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    prepare(args.workers)
    pin = sha256(signed.RECEIPT.read_bytes()).hexdigest()
    if args.generate:
        import clarabel

        fresh, reused = run(args.workers)
        record = dict(point_input_sha256=pin, rate=str(transport.RHO),
                      clarabel=clarabel.__version__, fresh=fresh, reused=reused)
        with lzma.open(args.generate, "wt", encoding="utf-8", preset=6) as out:
            json.dump(record, out, sort_keys=True, separators=(",", ":"))
    else:
        with lzma.open(args.verify, "rt", encoding="utf-8") as file:
            record = json.load(file)
        if record["point_input_sha256"] != pin or record["rate"] != str(transport.RHO):
            raise ValueError("Unexpected frozen point input")
    for mode in ("fresh", "reused"):
        cases = record[mode]
        print(mode, dict(Counter(case["status"] for case in cases)), "directed point rays", verify(cases))


if __name__ == "__main__":
    main()
