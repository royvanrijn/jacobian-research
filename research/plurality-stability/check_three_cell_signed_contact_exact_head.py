"""Directed complete-subtree tests with adaptive, exact spectral-head bounds."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

import check_three_cell_signed_contact_band_frontier as frontier
import check_three_cell_signed_contact_global as point
import check_three_cell_signed_contact_spectral_export as spectral
from check_three_cell_signed_contact_band import simplex_values
from check_three_cell_signed_contact_projection import mean_bounds, propagated_bounds
from check_three_cell_signed_contact_signed_transfer import path_id
from three_cell_signed_contact_projection import projected_second_moment_box


HERE = Path(__file__).parent
PILOT = HERE / "three_cell_signed_contact_winner_transport_experiment.json"
RECEIPT = HERE / "three_cell_signed_contact_exact_head_verification.json"
BAND = (Fraction(749,1000),Fraction(751,1000))
SLOPE_VALUE, CONTRACTION = 7,8
NAMES = {i:name for i,name in enumerate(frontier.NAMES)} | {
    SLOPE_VALUE:"slope-value", CONTRACTION:"contraction"
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def band_bounds():
    record = frontier.load(frontier.RECEIPT)
    interval = tuple(map(Fraction,record["interval"]))
    if interval!=BAND or record["root"]!=point.encode(point.ROOT):
        raise ValueError("Unexpected original-root input")
    degree = record["degree"]
    base = spectral.contact_rows(*interval,degree)
    upper = spectral.contact_rows(*interval,degree,tuple(map(Fraction,record["upper_anchors"])))
    # Discard conditional rows to obtain a test for every right contact.
    bank = [row for row in frontier.read_bank(record["supports"],base,upper) if not row[2]]
    parent = frontier.SpatialBand(record["spatial_sha256"],interval)
    full_bank = frontier.read_bank(record["supports"],base,upper)
    summary,unresolved = frontier.replay(record["tree"],-base[3][1],full_bank,parent,True)
    if summary!=record["summary"]:
        raise ValueError("Malformed parent proof tree")
    boxes = {path_id(entry["path"]):tuple(tuple(map(Fraction,ends)) for ends in entry["box"])
             for entry in unresolved}
    return -base[3][1],bank,parent,boxes


def slope_value_floor():
    left,right = BAND
    sl,dl,_ = simplex_values(left)
    sr,dr,_ = simplex_values(right)
    domain = point.number(left).union(point.number(right))
    value,prime,second = simplex_values(domain)
    target = 3*(value-arb(1)/3)-domain*prime
    slope = 2*prime-domain*second
    # If C(r)/r decreases, that price and 2 W1 + r W2 move in
    # opposite directions. A necessary cut is attained at the right endpoint.
    if domain*slope-target<0:
        return spectral.lower(3*(sr-arb(1)/3)-point.number(right)*dr)
    if slope>0:
        return spectral.lower(3*(sl-arb(1)/3)-point.number(left)*dl)
    return spectral.lower(3*(sl-arb(1)/3)-point.number(right)*dr)


def slope_excluded(weights, lower):
    right = BAND[1]
    return 2*right*weights[0][1]+right**2*weights[1][1]<lower


def split_scores(box):
    """Reduction of the exact tangent remainder for 2u W1 + u^2 W2."""
    u = BAND[1]
    d = tuple((hi-lo)/2 for lo,hi in box)
    return tuple(
        2*u*Fraction(9,8)*(2 if i==1 else 1)*d[i]**2 if i<3 else
        u*u*(Fraction(3,2)*d[i]**2+d[i]*d[i+3 if i<6 else i-3])
        for i in range(9)
    )


def remainder(box):
    u = BAND[1]
    d = tuple((hi-lo)/2 for lo,hi in box)
    return 3*u*(d[0]**2+2*d[1]**2+d[2]**2) + 2*u*u*sum(
        a*a+a*b+b*b for a,b in zip(d[3:6],d[6:9],strict=True)
    )


@lru_cache(maxsize=16384)
def contract_centroids(box):
    a,b,d = box
    a = max(a[0],Fraction(0)),a[1]
    d = max(d[0],Fraction(0)),d[1]
    if a[0]>a[1] or d[0]>d[1]:
        return None
    radius = spectral.upper(point.number(a[1]*d[1]).sqrt())
    b = max(b[0],-radius),min(b[1],radius)
    if b[0]>b[1]:
        return None
    b2 = Fraction(0) if b[0]<=0<=b[1] else min(v*v for v in b)
    if b2:
        if not a[1] or not d[1]:
            return None
        a,d = (max(a[0],b2/d[1]),a[1]),(max(d[0],b2/a[1]),d[1])
    return None if a[0]>a[1] or d[0]>d[1] else (a,b,d)


@lru_cache(maxsize=16384)
def integer_second_box(box):
    return projected_second_moment_box(point.moments(((0,0),)*3+box))


def contract_projected(bounds, box):
    """Outward interval propagation using the retained scaled-integer rows."""
    lows,highs = map(list,box)
    for _ in range(2):
        for form,lower,upper in bounds:
            terms = tuple((c*lows[j],c*highs[j]) if c>0 else (c*highs[j],c*lows[j])
                          for j,c in form)
            total_lo,total_hi = sum(lo for lo,_ in terms),sum(hi for _,hi in terms)
            if total_lo>upper or total_hi<lower:
                return None
            for (j,c),(lo,hi) in zip(form,terms,strict=True):
                a,b = lower-total_hi+hi,upper-total_lo+lo
                if c<0:
                    a,b = b,a
                lows[j],highs[j] = max(lows[j],a//c),min(highs[j],-(-b//c))
                if lows[j]>highs[j]:
                    return None
    return tuple(lows),tuple(highs)


@lru_cache(maxsize=16384)
def unscale(value, diagonal):
    denom = arb(3<<42)*(arb(2).sqrt() if diagonal else 1)
    return point.endpoints(arb(value)/denom)


def contract(box):
    c = contract_centroids(box[:3])
    if c is None or mean_bounds(c) is None:
        return None
    old = integer_second_box(box[3:])
    bounds = contract_projected(propagated_bounds(c),old)
    if bounds is None:
        return None
    low,high = bounds
    second = []
    for i,((lo,hi),a,b) in enumerate(zip(box[3:],low[:6],high[:6],strict=True)):
        diag = i%3!=1
        left = lo if a==old[0][i] else max(lo,unscale(a,diag)[0])
        right = hi if b==old[1][i] else min(hi,unscale(b,diag)[1])
        if left>right:
            return None
        second.append((left,right))
    total = tuple((-unscale(high[i],i%3!=1)[1],-unscale(low[i],i%3!=1)[0])
                  for i in range(6,9))
    return c+tuple(second),total


def pair_upper(u, v, total):
    """Convex quadratic maximum on a rectangle clipped by a sum strip."""
    vertices = [(x,y) for x in u for y in v if total[0]<=x+y<=total[1]]
    vertices += [(x,s-x) for x in u for s in total if v[0]<=s-x<=v[1]]
    vertices += [(s-y,y) for y in v for s in total if u[0]<=s-y<=u[1]]
    return max((2*(x*x+x*y+y*y) for x,y in vertices),default=None)


def weight_bounds(bounded, total):
    first,second = frontier.weight_ranges(bounded)
    tops = [pair_upper(u,v,s) for u,v,s in zip(bounded[3:6],bounded[6:9],total,strict=True)]
    if None in tops:
        return None
    maximum = sum(tops)
    if maximum<second[0]:
        return None
    return first,(second[0],min(second[1],maximum))


def cheap_reason(box, floor, bank, lower):
    prepared = contract(box)
    if prepared is None:
        return CONTRACTION,box
    bounded,total = prepared
    weights = weight_bounds(bounded,total)
    if weights is None:
        return CONTRACTION,box
    if slope_excluded(weights,lower):
        return SLOPE_VALUE,bounded
    reason = frontier.feasibility_reason(bounded,floor,bank)
    if reason!=frontier.UNRESOLVED:
        return reason,bounded
    if weights[1][1]<frontier.second_range(bounded[3:])[1]:
        estimates = tuple(tuple(map(float,ends)) for ends in weights)
        for index,proof in enumerate(bank):
            a,b,_,bound = proof
            estimate = max(a*x for x in estimates[0])+max(b*x for x in estimates[1])
            if estimate<float(bound)+1e-12 and frontier.violates_support(proof,weights):
                return frontier.BANK+index,bounded
    return frontier.UNRESOLVED,bounded

def spatial_valid(parent, name, box):
    witness = parent.witnesses[name]
    rows,heads = spectral.box_rows(parent.rows,box,witness["sources"],parent.exports,parent.degree)
    return spectral.separation(rows,box,heads,witness["dual"],parent.interval)>0


def nearby_sources(parent, path, count):
    def common(name):
        return next((i for i,(a,b) in enumerate(zip(name,path)) if a!=b),min(len(name),len(path)))
    return sorted(parent.witnesses,key=lambda name:(-common(name),name))[:count]


def build_tree(box, floor, bank, parent, lower, depth, method, sources):
    reason,bounded = cheap_reason(box,floor,bank,lower)
    if reason!=frontier.UNRESOLVED:
        return reason
    # Reuse the same directed row combination on descendants of a neighboring box.
    for name in sources if depth==0 else ():
        if spatial_valid(parent,name,bounded):
            return name
    if not depth:
        return frontier.UNRESOLVED
    scores = (split_scores(bounded) if method=="secant" else
              tuple((hi-lo)/(b-a) for (lo,hi),(a,b) in zip(bounded,point.ROOT,strict=True)))
    axis = max(range(9),key=scores.__getitem__)
    if not scores[axis]:
        return frontier.UNRESOLVED
    return [axis,*(build_tree(child,floor,bank,parent,lower,depth-1,method,sources)
                   for child in point.children(box,axis))]


def is_closed(tree):
    if type(tree) is list:
        return all(is_closed(child) for child in tree[1:])
    return tree!=frontier.UNRESOLVED


def replay_tree(tree, box, floor, bank, parent, lower):
    summary = Counter()
    unresolved_remainder = Fraction(0)

    def visit(node,x,depth):
        nonlocal unresolved_remainder
        if type(node) is list:
            if len(node)!=3 or type(node[0]) is not int or not 0<=node[0]<len(x):
                raise ValueError("Invalid complete binary subdivision")
            for child,current in zip(node[1:],point.children(x,node[0]),strict=True):
                visit(child,current,depth+1)
            return
        fraction = Fraction(1,1<<depth)
        if node==frontier.UNRESOLVED:
            summary["unresolved"] += 1
            summary["unresolved_fraction"] += fraction
            prepared = contract(x)
            unresolved_remainder = max(unresolved_remainder,remainder(prepared[0] if prepared else x))
            return
        prepared = contract(x)
        weights = weight_bounds(*prepared) if prepared is not None else None
        if type(node) is str:
            if weights is None or node not in parent.witnesses or not spatial_valid(parent,node,prepared[0]):
                raise ValueError("Failed inherited spatial witness")
            name = "reused-spatial"
        elif type(node) is not int:
            raise ValueError("Malformed proof leaf")
        elif node==CONTRACTION:
            if weights is not None:
                raise ValueError("Nonempty contracted box")
            name = NAMES[node]
        else:
            if weights is None:
                raise ValueError("Empty contracted box needs contraction tag")
            if node==SLOPE_VALUE:
                if not slope_excluded(weights,lower):
                    raise ValueError("Failed joint slope-value cut")
            elif frontier.BANK<=node<frontier.BANK+len(bank):
                if not frontier.violates_support(bank[node-frontier.BANK],weights):
                    raise ValueError("Failed spectral support cut")
            else:
                frontier.check_leaf(prepared[0],(),node,floor,bank,None)
            name = NAMES.get(node,"spectral-support")
        summary[name] += 1
        summary["excluded_fraction"] += fraction

    visit(tree,box,0)
    if summary["unresolved_fraction"]+summary["excluded_fraction"]!=1:
        raise ValueError("The complete binary subtree must cover its parent")
    result = {k:str(v) if isinstance(v,Fraction) else v for k,v in summary.items()}
    result.setdefault("unresolved",0)
    result.setdefault("unresolved_fraction","0")
    result.setdefault("excluded_fraction","0")
    result["unresolved_max_remainder"] = str(unresolved_remainder)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generate",type=Path)
    mode.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    parser.add_argument("--depth",type=int,default=9)
    parser.add_argument("--sources",type=int,default=1)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--path",action="append")
    selection.add_argument("--scan-closed",action="store_true",
                           help="retain complete secant closures from the entire original D3 frontier")
    args = parser.parse_args()
    if args.scan_closed and not args.generate:
        parser.error("--scan-closed requires --generate")
    if args.depth<0 or args.sources<0:
        parser.error("Depth and spatial-source count must be nonnegative")
    ctx.prec = spectral.PRECISION
    floor,bank,parent,boxes = band_bounds()
    lower = slope_value_floor()
    fingerprint = digest(frontier.RECEIPT)
    if args.generate:
        paths = args.path or frontier.load(PILOT)["sample"]
        if args.scan_closed:
            paths = [path for path,box in boxes.items() if not frontier.outside_wedge(box)]
        if len(set(paths))!=len(paths) or any(path not in boxes for path in paths):
            parser.error("Choose distinct unresolved original-band paths")
        record = {"parent_sha256":fingerprint,"band":list(map(str,BAND)),
                  "depth":args.depth,"sources":args.sources,"parents":[]}
        for path in paths:
            box = boxes[path]
            sources = nearby_sources(parent,path,args.sources)
            secant = build_tree(box,floor,bank,parent,lower,args.depth,"secant",sources)
            if args.scan_closed and not is_closed(secant):
                continue
            width = build_tree(box,floor,bank,parent,lower,args.depth,"width",sources)
            record["parents"].append({"path":path,"trees":{"secant":secant,"width":width}})
    else:
        record = frontier.load(args.verify)
        if record["parent_sha256"]!=fingerprint or record["band"]!=list(map(str,BAND)):
            raise ValueError("The receipt has a different original band")
    paths = [entry["path"] for entry in record["parents"]]
    if not paths or len(set(paths))!=len(paths) or any(path not in boxes for path in paths):
        raise ValueError("Expected distinct surviving original-band parents")
    result = {}
    for entry in record["parents"]:
        path = entry["path"]
        if set(entry["trees"])!={"width","secant"}:
            raise ValueError("Expected both branch controls")
        result[path] = {method:replay_tree(tree,boxes[path],floor,bank,parent,lower)
                        for method,tree in entry["trees"].items()}
    if args.generate:
        record["summary"] = result
        frontier.save(args.generate,record)
    elif result!=record["summary"]:
        raise ValueError("Stored full-subtree counts disagree with directed replay")
    print(json.dumps(result,sort_keys=True))


if __name__=="__main__":
    main()
