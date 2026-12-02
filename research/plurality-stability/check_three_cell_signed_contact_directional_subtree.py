
"""Replay a complete binary moment subtree with rational directional conic cuts."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_signed_contact_directional_head as directions
import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_global import children
from three_cell_signed_contact_shared_head import full_branch
from three_cell_signed_contact_winner_transport import DEGREE, SURVIVOR


BAND = exact.BAND
RECEIPT = Path(__file__).with_name("three_cell_signed_contact_directional_subtree_verification.json.xz")
ROOT = SURVIVOR
MATCHED_DEPTH = 4
CHEAP_OPEN = exact.frontier.UNRESOLVED


def archive_pins():
    return {
        "signed_point": exact.digest(signed.RECEIPT),
        "original_band": exact.digest(signed.frontier.RECEIPT),
    }


def setup_replay(workers):
    global FLOOR, BANK, PRIOR, ROOT_BOX, LOWER, SETUP
    ctx.prec = signed.PRECISION
    FLOOR, BANK, PRIOR, boxes = exact.band_bounds()
    ROOT_BOX = boxes[ROOT]
    if ROOT_BOX != signed.path_box(ROOT):
        raise ValueError("The principal path does not match the unresolved original band")
    LOWER = exact.slope_value_floor()
    caps, grid, _, whiten, local, reference = signed.prepare(signed.read_record(signed.RECEIPT), workers)
    SETUP = grid, whiten, local, reference, caps


def cheap_cut(box):
    reason, bounded = exact.cheap_reason(box, FLOOR, BANK, LOWER)
    return (reason if reason != CHEAP_OPEN else None), bounded


def proposed_ray(box, interval, rate, options, initial):
    problem, lift = directions.assemble(box, SETUP, rate, interval)
    framing = tuple((c-h,c+h) for c,h in zip(lift.centers,lift.radii,strict=True))
    reused = [directions.transfer_direction(vector, source, framing) for source, vector in initial]
    result = directions.search(problem, lift, reused, iterations=options.psd_iterations)
    return problem, result, framing


def point_pairing(problem, box, node):
    rate = Fraction(node["rate"])
    ray = node["ray"]
    upper = signed.parametric_bound(problem, box, (rate,rate), DEGREE, ray)
    weights = tuple(ray[len(problem.equalities)+i] for i in problem.target_rows)
    if not upper < 0:
        return None
    return upper, weights


def interpolation_upper(box, left, right, a, b):
    # Any common positive normalization preserves feasibility of the dual cone.
    # Choose the slope when present and also test sums of contact multipliers.
    choices = ((a[1][2],b[1][2]), (sum(a[1]),sum(b[1])), (signed.UNIT, signed.UNIT))
    bounds = []
    for na,nb in choices:
        if not (na>0 and nb>0):
            continue
        def normalized(pairing,n):
            value,weights = pairing
            return ((value*signed.arbq(Fraction(signed.UNIT,n))).upper(),
                    tuple(Fraction(y,n) for y in weights))
        bounds.append(signed.interpolation_bound(box,(left,right),DEGREE,
                                                normalized(a,na),normalized(b,nb)))
    return min(bounds)


def interpolated_chain(box, interval, options, initial, center_record=None):
    bounded = exact.contract(box)[0]
    cache = {}
    if center_record is not None:
        rate, problem, result, frame = center_record
        node = {k:result[k] for k in ("ray","directions")}
        node["rate"] = str(rate)
        cache[rate] = (node,point_pairing(problem,bounded,node))
        initial = [*initial,*[(frame,v) for v in node["directions"]]]

    def endpoint(rate):
        if rate in cache:
            return cache[rate]
        problem, result, _ = proposed_ray(box,interval,rate,options,initial)
        if result["ray"] is None:
            cache[rate] = None,None
        else:
            node = {k:result[k] for k in ("ray","directions")}
            node["rate"] = str(rate)
            cache[rate] = node,point_pairing(problem,bounded,node)
        return cache[rate]

    def edge(left,right,depth):
        a,ya = endpoint(left)
        b,yb = endpoint(right)
        if ya is None or yb is None:
            return None
        if interpolation_upper(bounded,left,right,ya,yb)<0:
            return [a,b]
        if not depth:
            return None
        middle = (left+right)/2
        l = edge(left,middle,depth-1)
        if l is None:
            return None
        h = edge(middle,right,depth-1)
        return None if h is None else l[:-1]+h

    return edge(*interval,options.rate_depth)


def replay_chain(box, interval, chain):
    rates = tuple(Fraction(node["rate"]) for node in chain)
    if (len(rates)<2 or rates[0]!=interval[0] or rates[-1]!=interval[1]
            or any(a>=b for a,b in zip(rates,rates[1:]))):
        raise ValueError("The rational ray chain must cover the entire leaf interval")
    bounded = exact.contract(box)[0]
    pairings = []
    for rate,node in zip(rates,chain,strict=True):
        problem,lift = directions.assemble(box,SETUP,rate,interval)
        directions.add_directions(lift,node["directions"])
        pairing = point_pairing(problem,bounded,node)
        if pairing is None:
            raise ValueError("Endpoint dual pairing must strictly separate")
        pairings.append(pairing)
    return max(interpolation_upper(bounded,l,r,a,b)
               for l,r,a,b in zip(rates,rates[1:],pairings,pairings[1:]))


def classify(box, rate_band, options, initial=()):
    center = sum(rate_band)/2
    try:
        problem,result,framing = proposed_ray(box,rate_band,center,options,initial)
    except ValueError as exc:
        if str(exc) != "Empty contracted head":
            raise
        return {"empty": True}
    ray = result["ray"]
    if ray is not None:
        upper = signed.parametric_bound(problem, exact.contract(box)[0], rate_band, DEGREE, ray)
        if upper < 0:
            return {"cone": {"directions": result["directions"], "ray": ray}}
        if options.interpolate:
            chain = interpolated_chain(box,rate_band,options,initial,(center,problem,result,framing))
            if chain is not None:
                return {"chain":chain}
        return {"open": "ray_without_band_margin"}
    return {"open": result["status"]}


def finish_job(job):
    box, interval, initial, options = job
    return finish(box, interval, options.head_depth, options, initial)

def finish(box, interval, depth, options, initial):
    reason, bounded = cheap_cut(box)
    if reason is not None:
        return {"cheap": reason}
    result = classify(box, interval, options, initial)
    if "open" not in result or not depth:
        return result
    scores = exact.split_scores(bounded)
    axis = max(range(9), key=scores.__getitem__)
    if not scores[axis]:
        return result
    return {"contract_split": [axis, *(finish(child, interval, depth-1, options, initial)
                                       for child in children(bounded, axis))]}


def matched_tree(path, leaves):
    if path in leaves:
        return leaves[path]
    axes = {int(p[len(path)]) for p in leaves if p.startswith(path)}
    if len(axes) != 1:
        raise ValueError("Expected a complete matched subtree")
    axis, = axes
    return {"head_split": [axis, *(matched_tree(path+str(axis)+str(side), leaves) for side in range(2))]}


def visit_leaves(tree, box, interval, index=()):
    action, content = next(iter(tree.items()))
    if action in ("head_split", "contract_split"):
        if action == "contract_split":
            excluded, box = cheap_cut(box)
            if excluded is not None:
                raise ValueError("An already excluded box cannot need contracted subdivision")
        axis, left, right = content
        for offset, (node, child) in enumerate(zip((left,right), children(box,axis), strict=True),1):
            yield from visit_leaves(node, child, interval, (*index,offset))
    elif action == "rate_split":
        left, right = content
        middle = sum(interval)/2
        yield from visit_leaves(left, box, (interval[0],middle), (*index,0))
        yield from visit_leaves(right, box, (middle,interval[1]), (*index,1))
    else:
        yield index, tree, box, interval


def set_nodes(tree, replacements, index=()):
    if index in replacements:
        return replacements[index]
    action, content = next(iter(tree.items()))
    if action in ("head_split", "contract_split"):
        axis, left, right = content
        return {action:[axis,set_nodes(left,replacements,(*index,1)),
                            set_nodes(right,replacements,(*index,2))]}
    if action == "rate_split":
        return {action:[set_nodes(node,replacements,(*index,k)) for k,node in enumerate(content)]}
    return tree


def selected_seeds(successful, index, limit):
    def common(item):
        key = item[0]
        return next((k for k,(a,b) in enumerate(zip(key,index)) if a!=b),min(len(key),len(index)))
    source = sorted(successful,key=lambda v:(-common(v),v[0]))
    return [(frame,vector) for _,frame,vectors in source for vector in vectors][:limit]


def replay_tree(tree):
    counts = Counter()
    margins, open_paths = [], []

    def visit(node, box, interval, path):
        if type(node) is not dict or len(node) != 1:
            raise ValueError("Expected one proof action per node")
        action, content = next(iter(node.items()))
        if action in ("head_split", "contract_split"):
            if action == "contract_split":
                inherited, box = cheap_cut(box)
                if inherited is not None:
                    raise ValueError("An already excluded box cannot need contracted subdivision")
            axis, left, right = content
            if type(axis) is not int or not 0 <= axis < len(box):
                raise ValueError("Invalid head subdivision axis")
            for side, (child, region) in enumerate(zip((left,right), children(box, axis), strict=True)):
                visit(child, region, interval, path+str(axis)+str(side))
        elif action == "rate_split":
            left, right = content
            middle = sum(interval)/2
            visit(left, box, (interval[0], middle), path)
            visit(right, box, (middle, interval[1]), path)
        elif action == "cheap":
            reason, _ = cheap_cut(box)
            if type(content) is not int or content != reason:
                raise ValueError("The inherited directed cut did not replay")
            counts[exact.NAMES.get(content, "spectral-support")] += 1
        elif action == "empty":
            try:
                directions.assemble(box, SETUP, sum(interval)/2, interval)
            except ValueError as exc:
                if str(exc) != "Empty contracted head" or content is not True:
                    raise
            else:
                raise ValueError("Nonempty contracted box")
            counts["empty-head"] += 1
        elif action == "cone":
            problem, lift = directions.assemble(box, SETUP, sum(interval)/2, interval)
            directions.add_directions(lift, content["directions"])
            upper = signed.parametric_bound(problem, exact.contract(box)[0], interval, DEGREE, content["ray"])
            if not upper < 0:
                raise ValueError(f"No directed conic separation on {path}")
            counts["directional-cone" if content["directions"] else "plain-cone"] += 1
            margins.append(upper)
        elif action == "chain":
            upper = replay_chain(box,interval,content)
            if not upper < 0:
                raise ValueError(f"No directed conic interpolation on {path}")
            kind = "directional-chain" if any(item["directions"] for item in content) else "plain-chain"
            counts[kind] += 1
            margins.append(upper)
        elif action == "open" and isinstance(content, str):
            counts["open"] += 1
            open_paths.append([path, *map(str, interval), content])
        else:
            raise ValueError("Invalid retained leaf proof")

    visit(tree, ROOT_BOX, BAND, ROOT)
    return dict(counts=dict(sorted(counts.items())), open_paths=open_paths,
                largest_upper_bound=None if not margins else max(margins).str(15))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--generate", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--reuse", type=int, default=4)
    parser.add_argument("--head-depth", type=int, default=0)
    parser.add_argument("--rate-depth", type=int, default=3)
    parser.add_argument("--interpolate", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--psd-iterations", type=int, default=8)
    args = parser.parse_args()
    setup_replay(args.workers)
    expected = {"pins": archive_pins(), "band": list(map(str, BAND)), "root": ROOT}
    if args.verify or args.resume:
        with lzma.open(args.verify or args.resume, "rt", encoding="utf-8") as file:
            record = json.load(file)
        if any(record.get(key) != value for key,value in expected.items()):
            raise ValueError("Unexpected band, original leaf, or frozen spatial inputs")
    if args.generate:
        if not args.resume:
            paths = full_branch(ROOT, sum(BAND)/2, MATCHED_DEPTH)
            tree = matched_tree(ROOT, {p:{"open":"unattempted"} for p in paths})
            record = dict(expected, tree=tree)
        else:
            assert record["summary"] == replay_tree(record["tree"])
        open_leaves, successful = [], []
        for index,node,box,interval in visit_leaves(record["tree"], ROOT_BOX, BAND):
            if "open" in node:
                open_leaves.append((index,box,interval))
            elif "cone" in node and node["cone"]["directions"]:
                _,lift = directions.assemble(box, SETUP, sum(interval)/2, interval)
                framing = tuple((c-h,c+h) for c,h in zip(lift.centers,lift.radii,strict=True))
                successful.append((index,framing,node["cone"]["directions"]))
        tasks = [(box,interval,selected_seeds(successful,index,args.reuse),args)
                 for index,box,interval in open_leaves]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replacements = {index:result for (index,*_),result in
                            zip(open_leaves,pool.map(finish_job,tasks),strict=True)}
        record["tree"] = set_nodes(record["tree"],replacements)
    summary = replay_tree(record["tree"])
    if args.generate:
        record["summary"] = summary
        with lzma.open(args.generate, "wt", encoding="utf-8", preset=6) as file:
            json.dump(record, file, separators=(",", ":"), sort_keys=True)
    elif record["summary"] != summary:
        raise ValueError("Stored counts or margins disagree")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
