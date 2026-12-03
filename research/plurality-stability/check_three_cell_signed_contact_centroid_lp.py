"""Directed centroid-coupled support rows for signed contact head trees."""

import argparse
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_signed_contact_directional_batch as batch
import check_three_cell_signed_contact_directional_subtree as subtree
import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_global as point
import check_three_cell_signed_contact_projected_lp as prior
from three_cell_signed_contact_projection import _direction_weights, _SUPPORT_BITS, _support_intercept
from check_three_cell_signed_contact_global import children, endpoints, number


HERE = Path(__file__).parent
RECEIPT = HERE / "three_cell_signed_contact_centroid_lp_verification.json.xz"
OBJ_SIZE = 13
UNIT = 1 << 40
D3_ROWS = ((-1, 0, 1), (0,-1,0))
NORMALS = ((1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2))
SLOPE_INDICES = (*range(97), *range(100, 257, 4), *range(272, 385, 16))


@lru_cache(maxsize=1)
def line_bank():
    with ctx.workprec(96):
        banks = []
        for num in (1,2):
            starts, hull = [], []
            for index in SLOPE_INDICES:
                slope = Fraction(index,32)
                intercept = Fraction(_support_intercept(arb(num)/3,arb(index)/32),
                                     1 << _SUPPORT_BITS)
                while hull:
                    old_slope, old_intercept = hull[-1]
                    cross = (old_intercept-intercept)/(slope-old_slope)
                    if len(hull)==1 or cross>starts[-1]:
                        break
                    hull.pop()
                    starts.pop()
                starts.append(cross if hull else None)
                hull.append((slope,intercept))
            banks.append((starts,hull))
        return tuple(banks)


def outward(coeff, rhs, bounded):
    """Charge each coefficient's full outward deviation on the true box."""
    center = []
    error = Fraction(0)
    for entry, (lo, hi) in zip(coeff,bounded,strict=True):
        if isinstance(entry, arb):
            low,high = endpoints(entry)
            center.append((low+high)/2)
            error += (high-low)/2*max(abs(lo),abs(hi))
        else:
            center.append(entry)
    return tuple(center),rhs+error


@lru_cache(maxsize=1)
def directions():
    root_three = arb(3).sqrt()
    def second(label, vect):
        if label == 0:
            return vect+(0,)*3
        if label == 1:
            return (0,)*3+vect
        return tuple(-entry for entry in vect)*2
    rows = []
    for u,w,*second_coeff in _direction_weights():
        for label in range(3):
            if label == 0:
                mean = (u,w,0)
            else:
                root_sign = root_three if label == 1 else -root_three
                mean = (-u/2,(u*root_sign-w)/2,w*root_sign/2)
            rows.append((mean,second(label,tuple(second_coeff))))
    return tuple(rows)


def support_indices(coeff, box, starts):
    pairs = tuple(zip(coeff,box,strict=True))
    left = sum(min(a*l,a*h,b*l,b*h) for (a,b),(l,h) in pairs)
    right = sum(max(a*l,a*h,b*l,b*h) for (a,b),(l,h) in pairs)
    values = (left,(left+right)/2,right)
    return sorted({(-1 if x<0 else 1,bisect_right(starts,abs(x),1)-1) for x in values})


@lru_cache(maxsize=16384)
def coupled_supports(centroid):
    rows = []
    for mean, second in directions():
        exact = tuple(map(endpoints,(number(x) for x in mean)))
        for p,((starts,bank),polarity) in enumerate(zip(line_bank(),(-1,1),strict=True),1):
            for sign,i in support_indices(exact,centroid,starts):
                s,b = bank[i]
                rows.append((tuple(t*number(sign*s) for t in mean)
                             + tuple(polarity*t for t in second)+(0,)*4,
                             Fraction(p,3)-b))
    return tuple(rows)


def rows_and_box(bounded, totals, *, spectral=True):
    existing, old_box = prior.affine_rows(bounded,totals)
    w1,_ = exact.weight_bounds(bounded,totals)
    box = bounded[:3]+old_box+(w1,)
    rows = [((0,)*3+coef+(0,),rhs) for coef,rhs in existing]
    rows.extend(outward(coef,rhs,box) for coef,rhs in coupled_supports(bounded[:3]))
    for a,b in NORMALS:
        rows.append(((-a*a,-2*a*b,-b*b)+(0,)*10,Fraction(0)))
    for row in D3_ROWS:
        rows.append((row+(0,)*10,Fraction(0)))
    root = arb(3).sqrt()
    rows.append(outward((-root,2,root)+(0,)*10,Fraction(0),box))

    # W1 has one true value for all the spectral supports and for the objective.
    weights = (Fraction(3,2),Fraction(3),Fraction(3,2))
    center = tuple((l+h)/2 for l,h in bounded[:3])
    square_rhs = -sum(w*l*h for w,(l,h) in zip(weights,bounded[:3],strict=True))
    rows.append((tuple(-w*(l+h) for w,(l,h) in zip(weights,bounded[:3],strict=True))
                 +(0,)*9+(1,),square_rhs))
    tangent_const = sum(w*x*x for w,x in zip(weights,center,strict=True))
    rows.append((tuple(2*w*x for w,x in zip(weights,center,strict=True))
                 +(0,)*9+(-1,),tangent_const))

    for j in range(3):
        x,y = [(lo+hi)/2 for lo,hi in (bounded[j+3],bounded[j+6])]
        # Tangent lower bound for z_j=x*x+y*y+(x+y)^2 at the box center.
        rows.append((prior.row(OBJ_SIZE,((j+3,4*x+2*y),(j+6,2*x+4*y),(j+9,-1))),
                     2*(x*x+x*y+y*y)))
    rows.append(((0,)*9+(1,)*4,Fraction(2,3)))
    if spectral:
        for a,b,_,floor in subtree.BANK:
            rows.append(((0,)*9+(-b,-b,-b,-a),-floor))
    return rows,box


def objective():
    u = exact.BAND[1]
    return (0,)*9+(u*u,)*3+(2*u,)


def bound(rows,box,witness,*,target=None):
    residual = list(objective() if target is None else target)
    result = Fraction(0)
    last = -1
    for i,y in witness:
        if type(i) is not int or type(y) is not int or not last<i<len(rows) or not 0<y<1<<52:
            raise ValueError("Invalid centroid LP multiplier")
        last = i
        y = Fraction(y,UNIT)
        coeff,rhs = rows[i]
        result += y*rhs
        for j,value in enumerate(coeff):
            residual[j] -= y*value
    return result+sum(max(a*l,a*u) for a,(l,u) in zip(residual,box,strict=True))


def solve(bounded,totals):
    import numpy as np
    from scipy.optimize import linprog
    rows,box = rows_and_box(bounded,totals)
    a,b = zip(*rows,strict=True)
    opt = linprog(-np.asarray(objective(),dtype=float),A_ub=np.asarray(a,dtype=float),
                  b_ub=np.asarray(b,dtype=float),bounds=np.asarray(box,dtype=float),method="highs")
    return rows,box,opt


def propose(bounded,totals):
    rows,box,opt = solve(bounded,totals)
    # A numerical infeasibility result itself is never used.
    if opt.status==2:
        import numpy as np
        from scipy.optimize import linprog
        a,b = zip(*rows,strict=True)
        a = np.asarray(a,dtype=float)
        b = np.asarray(b,dtype=float)
        x = linprog(np.r_[-np.asarray(objective(),dtype=float),1000.0],
                    A_ub=np.c_[a,-np.ones(len(rows))],b_ub=b,
                    bounds=[*np.asarray(box,dtype=float),(0,None)],method="highs")
        opt = x
    if not opt.success or -opt.fun > float(subtree.LOWER)+1e-8:
        return None
    ray = [round(-x*UNIT) for x in opt.ineqlin.marginals]
    witness = [[i,y] for i,y in enumerate(ray) if y>0]
    return witness if bound(rows,box,witness)<subtree.LOWER else None


def cheap(box):
    return subtree.cheap_cut(box)


def previous_reason(bounded,totals,first):
    return prior.propose(bounded,totals,first,subtree.LOWER)


def build(box,depth,late,which):
    reason,bounded = cheap(box)
    if reason is not None:
        return {"cheap":reason}
    contracted,totals = exact.contract(box)
    if depth<=late:
        if which=="joint":
            witness = propose(contracted,totals)
            if witness is not None:
                return {"joint":witness}
        elif which=="projected":
            first,_ = exact.weight_bounds(contracted,totals)
            witness = previous_reason(contracted,totals,first[1])
            if witness is not None:
                return {"projected":witness}
    if not depth:
        return {"open":True}
    scores = exact.split_scores(bounded)
    axis = max(range(9),key=scores.__getitem__)
    if not scores[axis]:
        return {"open":True}
    sub = []
    for child in children(bounded,axis):
        node = build(child,depth-1,late,which)
        if "open" in node:
            return node
        sub.append(node)
    return {"split":[axis,*sub]}


def replay(box,proof,counts):
    (action,value), = proof.items()
    reason,bounded = cheap(box)
    if action=="cheap":
        if type(value) is not int or reason!=value:
            raise ValueError("Invalid directed terminal")
        counts[exact.NAMES.get(value,"spectral-support")]+=1
    elif action=="split":
        axis,*sub = value
        if reason is not None or type(axis) is not int or not 0<=axis<len(box):
            raise ValueError("Invalid centroid proof split")
        for child,node in zip(children(bounded,axis),sub,strict=True):
            replay(child,node,counts)
    elif action in ("joint", "geometry"):
        if reason is not None:
            raise ValueError("Centroid dual used after an exact terminal")
        contracted,totals = exact.contract(box)
        spectral = action == "joint"
        rows,limits = rows_and_box(contracted,totals,spectral=spectral)
        target = None if spectral else (0,)*OBJ_SIZE
        threshold = subtree.LOWER if spectral else 0
        if not bound(rows,limits,value,target=target)<threshold:
            raise ValueError("Centroid-head dual does not exclude")
        counts[action]+=1
    else:
        raise ValueError("Unexpected open or search-only terminal")


def rank(task):
    p,box = task
    reason,_ = cheap(box)
    if reason is not None:
        return float("-inf"),p
    contracted,totals = exact.contract(box)
    _,_,opt = solve(contracted,totals)
    if opt.status==2:
        return float("-inf"),p
    return (-opt.fun-float(subtree.LOWER) if opt.success else float("inf")),p


def work(job):
    path,box,depth,late,which = job
    tree = build(box,depth,late,which)
    if "open" in tree:
        return path,None
    if which=="joint":
        replay(box,tree,Counter())
    return path,tree


def replay_job(job):
    p,b,t = job
    counts = Counter()
    replay(b,t,counts)
    return p,dict(counts)


def load(path):
    with lzma.open(path,"rt",encoding="utf-8") as f:
        return json.load(f)


def save(path,data):
    with lzma.open(path,"wt",encoding="utf-8",preset=6) as f:
        json.dump(data,f,sort_keys=True,separators=(",",":"))


def headers():
    return dict(pins=prior.header()["pins"]|{"prior_projected":exact.digest(prior.RECEIPT)},
                band=list(map(str,exact.BAND)))


def eligible():
    old = set(load(batch.RECEIPT)["trees"])|set(load(prior.RECEIPT)["trees"])
    start = batch.eligible_boxes()
    return {p:b for p,b in start.items() if not any(batch.overlaps(p,q) for q in old)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--generate", type=Path)
    mode.add_argument("--merge", type=Path)
    parser.add_argument("--input", type=Path, action="append", default=[])
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--count", type=int, default=48)
    parser.add_argument("--depth", type=int, default=8)
    parser.add_argument("--late", type=int, default=3)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    if args.workers<1 or args.count<1 or args.offset<0 or not 0<=args.late<=args.depth:
        parser.error("Choose positive counts and coherent subdivision depths")
    if args.input and not args.merge:
        parser.error("Use --input only with --merge")
    header = headers()
    boxes = eligible()
    line_bank()
    directions()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        if args.verify:
            output = load(args.verify)
        elif args.merge:
            inputs = [load(p) for p in args.input]
            if not inputs or any(any(d.get(k)!=v for k,v in header.items()) for d in inputs):
                raise ValueError("Expected compatible projected proof receipts")
            trees = {}
            waves = []
            for d in inputs:
                waves.extend(d["waves"])
                for p,t in d["trees"].items():
                    if p in trees:
                        raise ValueError("A projected proof occurs twice")
                    trees[p]=t
            output = dict(header,trees=trees,waves=waves)
        else:
            print("Ranking",len(boxes),"original boxes",flush=True)
            selected = sorted(pool.map(rank,boxes.items(),chunksize=6))[args.offset:args.offset+args.count]
            paths = [p for _,p in selected]
            print("Testing",len(paths),"from",str(selected[:2]),flush=True)
            outcomes = dict(pool.map(work,((p,boxes[p],args.depth,args.late,"joint") for p in paths),chunksize=2))
            trees = {p:t for p,t in outcomes.items() if t is not None}
            wave = dict(tested=len(paths),depth=args.depth,late=args.late,offset=args.offset)
            if args.compare and trees:
                old = dict(pool.map(work,((p,boxes[p],args.depth,args.late,"projected") for p in trees),chunksize=2))
                wave["prior_only_closed"] = sum(x is not None for x in old.values())
            output = dict(header,trees=trees,waves=[wave])
        if any(output.get(k)!=v for k,v in header.items()):
            raise ValueError("Input fingerprints or band do not match")
        if any(path not in boxes for path in output["trees"]):
            raise ValueError("Proof overlaps a previous overlay or is not in the original root")
        results = dict(pool.map(replay_job,((p,boxes[p],t) for p,t in output["trees"].items()),chunksize=4))
    if args.verify and results!=output["summary"]:
        raise ValueError("Stored counts do not match the proof")
    if not args.verify:
        output["summary"] = results
        save(args.generate or args.merge,output)
    counts = Counter()
    for v in results.values():
        counts.update(v)
    print(json.dumps({"closed_representatives":len(results),"terminal":dict(counts),
                      "waves":output["waves"]},sort_keys=True))


if __name__=="__main__":
    main()
