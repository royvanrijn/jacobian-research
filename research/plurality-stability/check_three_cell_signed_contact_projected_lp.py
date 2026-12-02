"""Directed projected-head LP exclusions on the three-quarter correlation band.

HiGHS proposes dyadic multipliers. Replay uses rational arithmetic and
the existing directed projected-moment bounds, and does not invoke HiGHS.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
import json
import lzma
from pathlib import Path

from flint import arb

import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_directional_batch as batch
import check_three_cell_signed_contact_directional_subtree as subtree
from check_three_cell_signed_contact_projection import propagated_bounds
from check_three_cell_signed_contact_global import children, endpoints
from three_cell_signed_contact_projection import _SUPPORT_BITS


SCALE = 3 << _SUPPORT_BITS
UNIT = 1 << 40
OBJ = (0,)*6 + (1,)*3
RECEIPT = Path(__file__).with_name("three_cell_signed_contact_projected_lp_verification.json.xz")


def row(size, entries):
    result = [Fraction(0)]*size
    for i, value in entries:
        result[i] += value
    return tuple(result)


@lru_cache(maxsize=16384)
def projected_forms(centroids):
    # All irrational multipliers are enclosed before rationalizing. The tail
    # error is charged cheaply against |x_i| <= 1 on the normalized head box.
    root = arb(2).sqrt()
    rows = []
    for form, lower, upper in propagated_bounds(centroids):
        coeff = [arb(0)]*6
        for label_mode, weight in form:
            if label_mode < 6:
                coeff[label_mode] += weight * (root if label_mode%3 != 1 else 1)
            else:
                j = label_mode-6
                value = weight * (root if j != 1 else 1)
                coeff[j] -= value
                coeff[j+3] -= value
        exact = [endpoints(x) for x in coeff]
        center = tuple((lo+hi)/2 for lo,hi in exact)
        slack = sum((hi-lo)/2 for lo,hi in exact)
        rows.extend([(center+(0,)*3,Fraction(upper,SCALE)+slack),
                     (tuple(-x for x in center)+(0,)*3,Fraction(-lower,SCALE)+slack)])
    return rows


def affine_rows(bounded, totals):
    boxes = bounded[3:]
    rows = list(projected_forms(bounded[:3]))
    if any(not -1<=lo<=hi<=1 for lo,hi in boxes):
        raise ValueError("A projected head must lie in the unit cube")
    auxiliary_bounds = []
    for i, (x, y, total) in enumerate(zip(boxes[:3],boxes[3:],totals,strict=True)):
        xl,xu = x
        yl,yu = y
        tl,tu = total
        upper = exact.pair_upper(x,y,total)
        if upper is None:
            raise ValueError("An empty coefficient range must be closed by contraction")
        auxiliary_bounds.append((Fraction(0),upper))
        # W2 for this coefficient equals x^2+y^2+(x+y)^2.
        # The next row is the sum of three univariate secants.
        x_slope, y_slope, sum_slope = xl+xu, yl+yu, tl+tu
        x_square, y_square = xl*xu, yl*yu
        rows.append((row(9, [(i,-x_slope-sum_slope), (i+3,-y_slope-sum_slope), (i+6,1)]),
                     -x_square - y_square - tl*tu))
        # Two more affine majorants follow by bounding xy on its box.
        for ux, uy in ((xu,yl),(xl,yu)):
            rows.append((row(9, [(i,-2*(x_slope+uy)), (i+3,-2*(y_slope+ux)), (i+6,1)]),
                        -2*(x_square+y_square+ux*uy)))
    return rows, boxes + tuple(auxiliary_bounds)


def verify(rows, bounds, witness):
    # A nonnegative multiplier charges the affine residual on each box.
    c = list(OBJ)
    support = Fraction(0)
    old = -1
    for i, y in witness:
        if type(i) is not int or type(y) is not int or not old<i<len(rows) or not 0<y<1<<52:
            raise ValueError("Invalid projected-moment LP multiplier")
        old = i
        y = Fraction(y,UNIT)
        coeff, rhs = rows[i]
        support += y*rhs
        for j,value in enumerate(coeff):
            c[j] -= y*value
    return support+sum(max(a*l,a*u) for a,(l,u) in zip(c,bounds,strict=True))


def numerical_lp(bounded, totals):
    import numpy as np
    from scipy.optimize import linprog

    rows,bounds = affine_rows(bounded, totals)
    a, b = zip(*rows,strict=True)
    opt = linprog(-np.array(OBJ), A_ub=np.asarray(a,dtype=float),b_ub=np.asarray(b,dtype=float),
                  bounds=np.asarray(bounds,dtype=float),method="highs")
    return rows, bounds, opt


def propose(bounded, totals, first, slope_floor):
    rows, bounds, opt = numerical_lp(bounded, totals)
    u = exact.BAND[1]
    if opt.success and 2*float(u*first)-float(u*u)*opt.fun-float(slope_floor)<1e-8:
        ray = [round(-x*UNIT) for x in opt.ineqlin.marginals]
        w = [[i,y] for i,y in enumerate(ray) if y>0]
        if 2*u*first+u*u*verify(rows,bounds,w)<slope_floor:
            return w
    return None


def box_rank(box):
    p = exact.contract(box)
    weights = exact.weight_bounds(*p)
    right = exact.BAND[1]
    return 2*right*weights[0][1]+right**2*weights[1][1]-subtree.LOWER


def joint_rank(task):
    path,box = task
    contracted,totals = exact.contract(box)
    first, _ = exact.weight_bounds(contracted,totals)
    _,_,opt = numerical_lp(contracted,totals)
    u=exact.BAND[1]
    margin = (2*float(u*first[1])-float(u*u)*opt.fun-float(subtree.LOWER)
              if opt.success else float("inf"))
    return margin,path


def lp_tree(box, depth, min_depth):
    reason, bounded = subtree.cheap_cut(box)
    if reason is not None:
        return {"cheap":reason}
    contracted, totals = exact.contract(box)
    first, _ = exact.weight_bounds(contracted, totals)
    if depth <= min_depth:
        witness = propose(contracted, totals, first[1], subtree.LOWER)
        if witness is not None:
            return {"linear":witness}
    if not depth:
        return {"open":True}
    scores = exact.split_scores(bounded)
    axis = max(range(9),key=scores.__getitem__)
    if not scores[axis]:
        return {"open":True}
    lower = []
    for child in children(bounded,axis):
        tree = lp_tree(child, depth-1,min_depth)
        if "open" in tree:
            return tree
        lower.append(tree)
    return {"contract_split":[axis,*lower]}


def replay(box, tree, counts):
    (action,data), = tree.items()
    if action=="contract_split":
        reason,bounded = subtree.cheap_cut(box)
        axis,l,r=data
        if reason is not None or type(axis) is not int or not 0<=axis<len(box):
            raise ValueError("Invalid projected split")
        for child,node in zip(children(bounded,axis),(l,r),strict=True):
            replay(child,node,counts)
    elif action=="cheap":
        reason,_ = subtree.cheap_cut(box)
        if type(data) is not int or reason!=data or reason is None:
            raise ValueError("Invalid directed cut")
        counts[exact.NAMES.get(data,"spectral-support")]+=1
    elif action=="linear":
        if subtree.cheap_cut(box)[0] is not None:
            raise ValueError("A linear terminal requires an unresolved projected box")
        contracted, totals = exact.contract(box)
        first, _ = exact.weight_bounds(contracted,totals)
        rows,bounds = affine_rows(contracted,totals)
        u=exact.BAND[1]
        if not 2*u*first[1]+u*u*verify(rows,bounds,data)<subtree.LOWER:
            raise ValueError("No separation from rational projected-moment multiplier")
        counts["linear"]+=1
    else:
        raise ValueError("Open or unknown projected proof node")


def job(task):
    p, box, depth, min_depth=task
    proof=lp_tree(box,depth,min_depth)
    counts=Counter()
    if "open" not in proof:
        replay(box,proof,counts)
        return p,proof,dict(counts)
    return p,None,{}

def header():
    return dict(pins=batch.pins() | {"prior_batch":exact.digest(batch.RECEIPT)},
                band=list(map(str, exact.BAND)))


def replay_job(job):
    path,box,tree = job
    counts = Counter()
    replay(box,tree,counts)
    return path,dict(counts)


def replay_receipt(receipt, boxes, workers):
    if any(receipt.get(k)!=v for k,v in header().items()):
        raise ValueError("Unexpected band or input receipt fingerprints")
    trees = receipt["trees"]
    if not trees or any(path not in boxes for path in trees):
        raise ValueError("Expected distinct previously uncounted original representatives")
    jobs = ((path, boxes[path], tree) for path,tree in trees.items())
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return dict(pool.map(replay_job, jobs, chunksize=4))


def generate(boxes, options):
    selected, tried, trials = {}, set(), []
    ranked = sorted(boxes, key=lambda p:(box_rank(boxes[p]),p))
    for trial, count, depth, min_depth in options.wave:
        if trial == "joint":
            tasks = ((p,b) for p,b in boxes.items() if p not in tried)
            with ProcessPoolExecutor(max_workers=options.workers) as pool:
                ranked = [p for _,p in sorted(pool.map(joint_rank,tasks,chunksize=8))]
            candidates = ranked[:count]
        else:
            candidates = [p for p in ranked if p not in selected][:count]
        tried.update(candidates)
        trials.append({"tested": len(candidates), "depth":depth,
                       "linear_max_remaining_depth":min_depth, "rank":trial})
        tasks = ((p, boxes[p], depth, min_depth) for p in candidates)
        with ProcessPoolExecutor(max_workers=options.workers) as pool:
            outcomes = list(pool.map(job, tasks, chunksize=2))
        for p, tree, _ in outcomes:
            if tree is not None:
                selected[p] = tree
        print(f"Completed a projected-head wave, cumulative parents closed {len(selected)}",
              flush=True)
    return dict(header(), trees=selected, waves=trials)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--generate", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--wave", nargs=3, type=int, action="append",
                        metavar=("COUNT", "DEPTH", "LP_REMAINING_DEPTH"))
    options = parser.parse_args()
    if options.workers<1:
        parser.error("Choose at least one worker")
    if options.wave is None:
        options.wave = (("box",64,8,2),("box",224,9,3),("joint",192,9,3))
    else:
        if any(c<1 or d<0 or not 0<=m<=d for c,d,m in options.wave):
            parser.error("Choose positive wave sizes and nonnegative search budgets")
        options.wave = tuple(("box",*wave) for wave in options.wave)
    prior = batch.read_receipt(batch.RECEIPT)["trees"]
    boxes = {p:b for p,b in batch.eligible_boxes().items()
             if not any(batch.overlaps(p, old) for old in prior)}
    receipt = batch.read_receipt(options.verify) if options.verify else generate(boxes, options)
    results = replay_receipt(receipt, boxes, options.workers)
    if options.verify:
        if results != receipt["summary"]:
            raise ValueError("Projected-head counts do not match exact replay")
    else:
        receipt["summary"] = results
        with lzma.open(options.generate, "wt", encoding="utf-8", preset=6) as out:
            json.dump(receipt, out, sort_keys=True, separators=(",",":"))
    counts = Counter()
    for c in results.values():
        counts.update(c)
    print(json.dumps({"closed_representatives":len(results), "terminal":dict(counts)},
                     sort_keys=True))


if __name__=="__main__":
    main()
