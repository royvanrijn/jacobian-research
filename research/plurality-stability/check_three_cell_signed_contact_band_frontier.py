"""Verify a complete moment-root partition over a correlation interval."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_signed_contact_global as point
import check_three_cell_signed_contact_spectral_export as spectral
from check_three_cell_signed_contact_projection import outside_wedge, sharp_reason
from check_three_cell_signed_contact_reuse import pair_max
from three_cell_signed_contact_geometry import centroid_reason, quadratic_geometry_reason


RECEIPT = Path(__file__).with_name("three_cell_signed_contact_band_frontier_verification.json.xz")
SPATIAL_BANDS = {
    key: Path(__file__).with_name(f"three_cell_signed_contact_spectral_export_{key}_verification.json")
    for key in ("narrow","high")
}
MASS = Fraction(2, 3)
RAY_UNIT = 1 << 42
UNRESOLVED, CENTROID, QUADRATIC, PROJECTED, PARSEVAL, RADIAL, SPATIAL = range(7)
BANK = 10
NAMES = ("unresolved","centroid","quadratic","projected","parseval","radial","spatial")
DIRECTIONS = ((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(1,-1),(-1,1),
              (1,2),(2,1),(-1,-2),(-2,-1),(1,-2),(2,-1),(-1,2),(-2,1),
              (1,3),(3,1),(-1,-3),(-3,-1),(1,-3),(3,-1),(-1,3),(-3,1))


def spectral_bound(rows, direction, ray):
    if len(ray)!=len(rows) or any(type(y) is not int or not 0<=y<=256*RAY_UNIT for y in ray):
        raise ValueError("Invalid rational multiplier in the spectral support bank")
    coefficients = spectral.mixed_coefficients(rows,[Fraction(y,RAY_UNIT) for y in ray])
    coefficients[0] += direction[0]
    coefficients[1] += direction[1]
    return MASS*min(coefficients)-sum(Fraction(y,RAY_UNIT)*b for y,(_,b) in zip(ray,rows))


def propose_bank(base, upper):
    import numpy as np
    from scipy.optimize import linprog

    bank = []
    for conditioned,rows in ((False,base),(True,upper)):
        if conditioned and len(upper)==len(base):
            continue
        a = np.array([x for x,_ in rows],dtype=float)
        b = np.array([y for _,y in rows],dtype=float)
        for direction in DIRECTIONS:
            target = np.zeros(a.shape[1])
            target[:2] = direction
            result = linprog([0]*len(rows)+[-1],
                             A_ub=np.column_stack(((b[:,None]-float(MASS)*a).T,np.ones(a.shape[1]))),
                             b_ub=float(MASS)*target,bounds=[(0,256)]*len(rows)+[(None,None)],
                             method="highs")
            if result.success:
                ray = [min(256*RAY_UNIT,max(0,round(float(x)*RAY_UNIT))) for x in result.x[:-1]]
                bank.append([*direction,conditioned,ray])
    return bank


def read_bank(records, base, upper):
    bank = []
    for a,b,conditional,ray in records:
        if type(a) is not int or type(b) is not int or not (a or b) or type(conditional) is not bool:
            raise ValueError("Invalid spectral support direction")
        rows = upper if conditional else base
        if conditional and len(rows)==len(base):
            raise ValueError("Conditional witness supplied with no conditional comparison")
        bank.append((a,b,conditional,spectral_bound(rows,(a,b),ray)))
    return bank


@lru_cache(maxsize=40000)
def centroid_possible(box, floor):
    a,b,d = point.centroid_entries(box)
    ahi,dhi = a.nonnegative_part().upper(),d.nonnegative_part().upper()
    b2 = min((b.abs_upper()**2).upper(),(ahi*dhi).upper())
    if 3*(ahi*ahi+dhi*dhi+2*b2)/2 < point.number(floor):
        return False
    # The historical geometry helper has a three-quarter contact floor.
    # Its other conclusions are independent of the contact rate.
    reason = centroid_reason(a,b,d)
    return reason is None or reason=="centroid-contact-psd"


@lru_cache(maxsize=40000)
def first_range(box):
    minima = [Fraction(0) if a<=0<=b else min(a*a,b*b) for a,b in box]
    maxima = [max(a*a,b*b) for a,b in box]
    return tuple(Fraction(3,2)*(a+2*b+d) for a,b,d in (minima,maxima))


@lru_cache(maxsize=40000)
def second_range(box):
    zero = Fraction(0)
    return (-sum(pair_max(-2,zero,zero,x,y) for x,y in zip(box[:3],box[3:],strict=True)),
            sum(pair_max(2,zero,zero,x,y) for x,y in zip(box[:3],box[3:],strict=True)))


def weight_ranges(box):
    return first_range(box[:3]),second_range(box[3:])


def violates_support(proof, weights):
    a,b,_,bound = proof
    return max(a*x for x in weights[0])+max(b*x for x in weights[1])<bound


def feasibility_reason(box, floor, bank, hint=None):
    if not centroid_possible(box[:3],floor):
        return CENTROID
    if hint==PROJECTED and sharp_reason(box) is not None:
        return PROJECTED
    head = point.moments(box)
    if quadratic_geometry_reason(head) is not None:
        return QUADRATIC
    if hint!=PROJECTED and sharp_reason(box) is not None:
        return PROJECTED
    if any(sum(point.square(x) for x in row)>arb(2)/9 for row in head):
        return PARSEVAL
    if sum(point.square((row[2]+row[4])/arb(2).sqrt()) for row in head)>arb(11)/50:
        return RADIAL
    weights = weight_ranges(box)
    if sum(w[0] for w in weights)>MASS:
        return PARSEVAL
    estimates = tuple(tuple(map(float,ends)) for ends in weights)
    for index,proof in enumerate(bank):
        a,b,_,bound = proof
        estimate = max(a*x for x in estimates[0])+max(b*x for x in estimates[1])
        if estimate<float(bound)+1e-12 and violates_support(proof,weights):
            return BANK+index
    return UNRESOLVED


def check_leaf(box, path, tag, floor, bank, spatial):
    if tag==UNRESOLVED:
        return
    if tag==CENTROID:
        valid = not centroid_possible(box[:3],floor)
    elif tag==PROJECTED:
        valid = sharp_reason(box) is not None
    elif tag==SPATIAL:
        valid = spatial is not None and spatial.check(path,box)
    else:
        head = point.moments(box)
        if tag==QUADRATIC:
            valid = quadratic_geometry_reason(head) is not None
        elif tag==PARSEVAL:
            valid = (sum(w[0] for w in weight_ranges(box))>MASS or
                     any(sum(point.square(x) for x in row)>arb(2)/9 for row in head))
        elif tag==RADIAL:
            valid = sum(point.square((row[2]+row[4])/arb(2).sqrt()) for row in head)>arb(11)/50
        elif BANK<=tag<BANK+len(bank):
            valid = violates_support(bank[tag-BANK],weight_ranges(box))
        else:
            raise ValueError("Unknown interval exclusion tag")
    if not valid:
        raise ValueError(f"No uniformly valid exclusion of type {tag} for {point.encode(box)}")


def learn_topology(record):
    """Use a point record for subdivision paths and test order alone."""
    if record["root"]!=point.encode(point.ROOT) or record["settings"].get("regret_coordinates"):
        raise ValueError("Incompatible subdivision hint root")
    root = [None,None,None]
    for entry in (*record["frontier"],*record["prunes"]):
        node = root
        for axis,side in entry["path"]:
            if type(axis) is not int or not 0<=axis<len(point.ROOT) or side not in (0,1):
                raise ValueError("Invalid hint split")
            if node[0] is None:
                if node[1] is not None:
                    raise ValueError("Subdivision hint descends through a leaf")
                node[0] = axis
            if node[0]!=axis:
                raise ValueError("Inconsistent split hints")
            if node[1+side] is None:
                node[1+side] = [None,None,None]
            node = node[1+side]
        if node[0] is not None or node[1] is not None:
            raise ValueError("Overlapping subdivision hints")
        node[1] = PROJECTED if entry.get("geometry")=="projected-sharp" else UNRESOLVED
    return root


def build_cover(topology, floor, bank, spatial, extra_depth, refine_before):
    def split(box, path, remaining, node):
        if node is not None and node[0] is not None:
            if node[1] is None or node[2] is None:
                raise ValueError("Subdivision hints miss a child of a split")
            axis = node[0]
            return [axis,*(split(child,path+((axis,i),),remaining,node[i+1])
                            for i,child in enumerate(point.children(box,axis)))]
        hint = node[1] if node is not None else None
        reason = feasibility_reason(box,floor,bank,hint)
        if (reason==UNRESOLVED or reason>=BANK and bank[reason-BANK][2]) and (
                spatial is not None and spatial.check(path,box)):
            return SPATIAL
        if reason!=UNRESOLVED or not remaining or len(path)>=refine_before:
            return reason
        axis = point.choose_axis(box,len(path))
        return [axis,*(split(child,path+((axis,i),),remaining-1,None)
                        for i,child in enumerate(point.children(box,axis)))]

    return split(point.ROOT,(),extra_depth,topology)


def coalesce(tree, box=point.ROOT):
    if type(tree) is not list:
        return tree
    children = point.children(box,tree[0])
    left,right = (coalesce(node,child) for node,child in zip(tree[1:],children,strict=True))
    if left==right==UNRESOLVED and outside_wedge(children[0])==outside_wedge(children[1]):
        return UNRESOLVED
    return [tree[0],left,right]


def replay(tree, floor, bank, spatial, materialize):
    count,depths,representative_depths = Counter(),Counter(),Counter()
    representatives = Counter()
    frontier = []

    def check(node, box, path):
        if type(node) is list:
            if len(node)!=3 or type(node[0]) is not int or not 0<=node[0]<len(box):
                raise ValueError("Invalid binary subdivision")
            axis = node[0]
            for side,child in enumerate(point.children(box,axis)):
                check(node[side+1],child,path+((axis,side),))
            return
        if type(node) is not int:
            raise ValueError("Invalid proof leaf")
        check_leaf(box,path,node,floor,bank,spatial)
        if node==UNRESOLVED:
            reason = "unresolved"
        elif node<BANK:
            reason = NAMES[node]
        else:
            reason = "conditional-spectrum" if bank[node-BANK][2] else "spectrum"
        count[reason] += 1
        depths[reason,len(path)] += 1
        if reason in ("unresolved","conditional-spectrum"):
            representative = not outside_wedge(box)
            if representative:
                representatives[reason] += 1
                representative_depths[reason,len(path)] += 1
            if materialize:
                frontier.append({"path":path,"box":point.encode(box),"reason":reason,
                                 "d3_representative":representative})

    check(tree,point.ROOT,())
    fraction = Counter()
    for (reason,depth),n in depths.items():
        fraction[reason] += Fraction(n,1<<depth)
    if sum(fraction.values())!=1:
        raise ValueError("Box tree does not have full root volume")
    wedge = Counter()
    for (reason,depth),n in representative_depths.items():
        wedge[reason] += Fraction(n,1<<depth)
    return ({"leaves":dict(count),"ambient_fraction":{k:str(v) for k,v in fraction.items()},
             "ordinary_unresolved":count["unresolved"]+count["conditional-spectrum"],
             "rightmost_unresolved":count["unresolved"],
             "ordinary_d3_representatives":sum(representatives.values()),
             "rightmost_d3_representatives":representatives["unresolved"],
             "ordinary_d3_ambient_fraction":str(sum(wedge.values())),
             "rightmost_d3_ambient_fraction":str(wedge["unresolved"])},frontier)


def load(path):
    data = path.read_bytes()
    return json.loads(lzma.decompress(data) if path.suffix==".xz" else data)


def save(path, document):
    data = (json.dumps(document,separators=(",",":"))+"\n").encode()
    path.write_bytes(lzma.compress(data) if path.suffix==".xz" else data)


class SpatialBand:
    def __init__(self, digest, intervals):
        candidates = [path.read_bytes() for path in SPATIAL_BANDS.values()]
        spatial_bytes = next((raw for raw in candidates if sha256(raw).hexdigest()==digest),None)
        if spatial_bytes is None:
            raise ValueError("Spatial manifest checksum does not match the root input")
        receipt = json.loads(spatial_bytes)
        archive_bytes = spectral.RECEIPT.read_bytes()
        if sha256(archive_bytes).hexdigest()!=receipt["archive_sha256"]:
            raise ValueError("Spatial cone archive checksum does not match its band manifest")
        if receipt.get("upper_anchors"):
            raise ValueError("The spatial attachment must use only unconditional anchors")
        archive = json.loads(lzma.decompress(archive_bytes))
        self.interval = intervals
        self.degree = receipt["degree"]
        self.rows = spectral.contact_rows(*intervals,self.degree)
        self.witnesses = {entry["path"]:entry for entry in receipt["exclusions"]}
        sources = sorted({s for row in receipt["exclusions"] for s in row["sources"]})
        self.exports = spectral.exports_for(archive,sources,1)

    @lru_cache(maxsize=1000)
    def check(self, path, box):
        key = "".join(str(axis)+str(side) for axis,side in path)
        witness = self.witnesses.get(key)
        if witness is None:
            return False
        rows,heads = spectral.box_rows(self.rows,box,witness["sources"],self.exports,self.degree)
        return spectral.separation(rows,box,heads,witness["dual"],self.interval)>0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--split-guide",type=Path)
    parser.add_argument("--materialize",type=Path)
    parser.add_argument("--interval",type=Fraction,nargs=2)
    parser.add_argument("--degree",type=int,default=48)
    parser.add_argument("--upper-anchor",type=Fraction,action="append",default=[])
    parser.add_argument("--spatial",nargs="?",const="narrow",choices=SPATIAL_BANDS,
                        help="Replay the selected spatial witness bank over the requested interval")
    parser.add_argument("--extra-depth",type=int,default=0)
    parser.add_argument("--refine-before",type=int,default=20)
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None):
        parser.error("Choose generation or replay")
    if args.generate and (args.interval is None or args.split_guide is None or args.extra_depth<0):
        parser.error("Generation needs the interval and a complete split guide")
    if args.verify and (args.interval is not None or args.split_guide or args.upper_anchor or args.spatial):
        parser.error("Replay uses only the settings in the retained complete tree")
    ctx.prec = spectral.PRECISION
    if args.generate:
        document = {"interval":list(map(str,args.interval)),"degree":args.degree,
                    "upper_anchors":list(map(str,args.upper_anchor)),"root":point.encode(point.ROOT),
                    "generation":{"extra_depth":args.extra_depth,"refine_before":args.refine_before}}
        if args.spatial:
            document["spatial_sha256"] = sha256(SPATIAL_BANDS[args.spatial].read_bytes()).hexdigest()
    else:
        document = load(args.verify)
    if document["root"]!=point.encode(point.ROOT):
        raise ValueError("Unexpected moment root")
    intervals = tuple(map(Fraction,document["interval"]))
    degree = document["degree"]
    anchors = tuple(map(Fraction,document["upper_anchors"]))
    base = spectral.contact_rows(*intervals,degree)
    upper = spectral.contact_rows(*intervals,degree,anchors)
    floor = -base[3][1]
    if args.generate:
        document["supports"] = propose_bank(base,upper)
    bank = read_bank(document["supports"],base,upper)
    spatial = (SpatialBand(document["spatial_sha256"],intervals)
               if "spatial_sha256" in document else None)
    if args.generate:
        topology = learn_topology(load(args.split_guide))
        document["tree"] = coalesce(build_cover(topology,floor,bank,spatial,args.extra_depth,args.refine_before))
    summary,frontier = replay(document["tree"],floor,bank,spatial,args.materialize)
    if args.generate:
        document["summary"] = summary
        save(args.generate,document)
    elif "summary" in document and document["summary"]!=summary:
        raise ValueError("Stored interval summary disagrees with the complete root replay")
    if args.materialize:
        save(args.materialize,{"interval":document["interval"],"upper_anchors":document["upper_anchors"],
                               "root":document["root"],"frontier":frontier})
    print(json.dumps({"interval":document["interval"],"upper_anchors":document["upper_anchors"],
                      **summary},sort_keys=True))


if __name__=="__main__":
    main()
