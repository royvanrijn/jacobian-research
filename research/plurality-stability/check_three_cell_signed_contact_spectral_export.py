"""Export spatial cone rays to shared Hermite spectrum constraints.

Each ray yields a necessary inequality for a balanced partition, independent
of the rate at which it might be a right contact. The directed spectral replay
covers only the listed moment boxes and correlation interval.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import arb, ctx
import numpy as np

from check_three_cell_signed_contact_band import FIRST_WEIGHT_FLOOR, simplex_values
from check_three_cell_signed_contact_coupled import (
    DEGREE, PRECISION, RECEIPT, RHO, UNIT, arbq, box_of, dual_affine,
    exact_endpoint, path_id,
)
from check_three_cell_signed_contact_global import ANCHORS, simplex_numbers
from check_three_cell_signed_contact_reuse import static_model


MASS = Fraction(2, 3)
REPLAY_UNIT = 1 << 60


def lower(value):
    return exact_endpoint(value.lower())


def upper(value):
    return exact_endpoint(value.upper())


@dataclass(frozen=True)
class SpectralExport:
    constant: Fraction
    head: tuple[Fraction, ...]
    stability: Fraction
    slope: Fraction
    first: Fraction
    defects: tuple[Fraction, ...]

    def coefficients(self, degree):
        mass, energy, square, slope = self.defects[-4:]
        a = self.stability-energy
        b = -self.slope-slope
        c = -square
        values = []
        for m in range(1,degree+1):
            if m<=DEGREE:
                value = (self.stability-m*self.slope)*RHO**m-self.defects[m-1]
                values.append(value+(self.first if m==1 else 0))
            else:
                values.append((a+b*m)*RHO**m+c*RHO**(2*m)-mass)
        # All three exponentials, including m RHO**m, are decreasing here.
        m = degree+1
        tail = (min(0,a)+m*min(0,b))*RHO**m+min(0,c)*RHO**(2*m)-mass
        return (*values,tail)

def export(settings, ray):
    """Keep the precise spectrum and head terms in the directed cone bound."""
    bins,local = settings["bins"], settings.get("local",False)
    if type(bins) is not int or bins not in (4,6) or type(local) is not bool or local and bins!=4:
        raise ValueError("Unsupported directed panel model")
    problem = static_model(bins,local,json.dumps(settings["whitening"],separators=(",",":")))
    offset,defect = dual_affine(problem,ray,drop_box=True)
    q = len(problem.equalities)
    e = Fraction(ray[problem.contact_equality],UNIT)
    s = Fraction(ray[q+problem.contact_slope],UNIT)
    f = Fraction(ray[q+problem.first_weight_floor],UNIT)
    head = problem.head_indices
    weights = tuple(range(problem.weight_indices[0],problem.weight_indices[0]+DEGREE+4))
    if problem.weight_indices!=weights[:2] or weights[-1]>=problem.variables:
        raise ArithmeticError("Unexpected frozen spectrum layout")
    special = set(head+weights)
    linear = tuple(defect[i].mid() for i in head)
    offset += sum((defect[i]-x).abs_upper() for i,x in zip(head,linear,strict=True))
    offset += sum(x.abs_upper() for i,x in enumerate(defect) if i not in special)
    stability,slope = simplex_numbers()
    offset = offset/UNIT+arbq(e)*(stability-arb(1)/3)-arbq(s)*slope+arbq(f*FIRST_WEIGHT_FLOOR)
    return SpectralExport(upper(offset),tuple(exact_endpoint(x)/UNIT for x in linear),e,s,f,
                          tuple(upper(defect[i])/UNIT for i in weights))


def contact_rows(left, right, degree, upper_anchors=()):
    if not 0<left<=right<1 or degree<DEGREE:
        raise ValueError("Expected an interval in (0,1) and sufficient spectral degree")
    if len(set(upper_anchors))!=len(upper_anchors) or any(not right<a<1 for a in upper_anchors):
        raise ValueError("Each distinct conditional upper anchor must lie above the band and below one")
    sl,_,_ = simplex_values(left)
    su,pu,_ = simplex_values(right)
    sl -= arb(1)/3
    su -= arb(1)/3
    modes = range(1,degree+1)
    rows = [
        (tuple(left**m for m in modes)+(0,),upper(su)),
        (tuple(-right**m for m in range(1,degree+2)),-lower(sl)),
        (tuple(m*left**m for m in modes)+(0,),upper(arbq(right)*pu)),
        ((-1,)+(0,)*degree,-lower(2*su/arbq(right)-pu)),
    ]
    for anchor in (*ANCHORS,*upper_anchors):
        stability,_,_ = simplex_values(anchor)
        rows.append((tuple(anchor**m for m in modes)+(0,),upper(stability-arb(1)/3)))
    return rows


def head_row(box, degree):
    if len(box)!=9 or any(not -1<=lo<=hi<=1 for lo,hi in box):
        raise ValueError("The retained moment box must lie in the unit cube")
    bound = Fraction(3,2)*sum(scale*max(l*l,h*h)
                              for (l,h),scale in zip(box[:3],(1,2,1),strict=True))
    return ((1,)+(0,)*degree,min(bound,upper(9/(8*arb.pi()))))


def right_hand_side(rows, box, heads, dual):
    rhs = sum(y*value for y,(_,value) in zip(dual,rows,strict=True))
    if heads:
        linear = tuple(sum(y*x for y,x in zip(dual[-len(heads):],column,strict=True))
                       for column in zip(*heads,strict=True))
        rhs += sum(max(c*l,c*h) for c,(l,h) in zip(linear,box,strict=True))
    return rhs


def mixed_coefficients(rows, dual):
    return [sum(y*x for y,x in zip(dual,column,strict=True))
            for column in zip(*(coefficients for coefficients,_ in rows),strict=True)]


def separation(rows, box, heads, dual, interval):
    """Verify a positive Farkas margin over the whole correlation interval."""
    if len(dual)!=len(rows) or any(type(x) is not int or not 0<=x<=REPLAY_UNIT for x in dual):
        raise ValueError("Invalid rational spectral dual vector")
    dual = [Fraction(x,REPLAY_UNIT) for x in dual]
    ordinary = MASS*min(mixed_coefficients(rows,dual))-right_hand_side(rows,box,heads,dual)
    left,right = interval
    if ordinary>0 or left==right:
        return ordinary

    # Combine the two exact tie rows and the exact slope row before varying r.
    # For each retained degree the resulting scalar function has an explicit
    # derivative. Using one variable r in this bound preserves cancellation.
    remaining = rows[3:]
    weights = dual[3:]
    a,b = arbq(dual[0]-dual[1]),arbq(dual[2])
    center,radius = (left+right)/2,(right-left)/2
    domain = arbq(left).union(arbq(right))
    st,sp,_ = simplex_values(center)
    _,dp,ddp = simplex_values(domain)
    constant_part = -a*(st-arb(1)/3)-b*arbq(center)*sp
    derivative_part = -(a+b)*dp-b*domain*ddp
    mass = arbq(MASS)
    gaps = []
    coefficients = mixed_coefficients(remaining,weights)
    for m,c in enumerate(coefficients[:-1],1):
        shift = mass*(a+b*m)
        local = mass*arbq(c)+shift*arbq(center**m)+constant_part
        derivative = derivative_part+shift*m*domain**(m-1)
        gaps.append(lower(local-arbq(radius)*derivative.abs_upper()))
    tail = mass*arbq(coefficients[-1]+min(0,dual[0]-dual[1])*right**len(coefficients))
    gaps.append(lower(tail+constant_part-arbq(radius)*derivative_part.abs_upper()))
    joint = min(gaps)-right_hand_side(remaining,box,heads,weights)
    return max(ordinary,joint)


def propose(rows, box, heads):
    from scipy.optimize import linprog

    a = np.array([list(map(float,x)) for x,_ in rows])
    b = np.array([float(y) for _,y in rows])
    ends = np.array(box,dtype=float)
    center,radius = ends.mean(axis=1),(ends[:,1]-ends[:,0])/2
    head = np.zeros((len(rows),len(box)))
    if heads:
        head[-len(heads):] = heads
    b += head@center
    inequalities = np.block([
        [(b[:,None]-float(MASS)*a).T,np.tile(radius,(a.shape[1],1)),np.ones((a.shape[1],1))],
        [head.T,-np.eye(len(box)),np.zeros((len(box),1))],
        [-head.T,-np.eye(len(box)),np.zeros((len(box),1))],
    ])
    result = linprog([0]*(len(rows)+len(box))+[-1],A_ub=inequalities,
                     b_ub=np.zeros(len(inequalities)),A_eq=[[1]*len(rows)+[0]*(len(box)+1)],b_eq=[1],
                     bounds=[(0,1)]*len(rows)+[(0,None)]*len(box)+[(None,None)],method="highs")
    if result.success and result.x[-1]>0:
        return [min(REPLAY_UNIT,max(0,round(float(x)*REPLAY_UNIT))) for x in result.x[:len(rows)]]
    return None


def rank_sources(fixed, names, exports, boxes, degree, count):
    from scipy.optimize import linprog

    matrix, rhs = zip(*fixed,strict=True)
    a,b = np.array(matrix,dtype=float),np.array(rhs,dtype=float)
    d = degree+1
    coefs = [exports[name].coefficients(degree) for name in names]
    lower_scores = []
    for row in coefs:
        result = linprog(np.array(row,dtype=float), A_ub=a,b_ub=b,A_eq=[np.ones(d)],
                         b_eq=[float(MASS)],bounds=(0,None),method="highs")
        if not result.success:
            raise ArithmeticError("No numerical common spectrum for the base constraints")
        lower_scores.append(result.fun)
    vals = np.array(boxes,dtype=float)
    centers = vals.mean(axis=2)
    radii = (vals[:,:,1]-vals[:,:,0])/2
    head = np.array([exports[name].head for name in names],dtype=float)
    constants = np.array([float(exports[name].constant) for name in names])
    scores = np.array(lower_scores)-constants-centers@head.T-radii@np.abs(head.T)
    return np.argsort(-scores,axis=1,kind="stable")[:,:count]


def export_task(name):
    settings,ray = TASKS[name]
    with ctx.workprec(PRECISION):
        return name,export(settings,ray)


def exports_for(archive, names, workers):
    global TASKS
    TASKS = {}
    for block in archive["blocks"]:
        for witness in block["witnesses"]:
            path = witness["path"]
            if path in TASKS:
                raise ValueError("Repeated source witness path")
            TASKS[path] = block,witness["ray"]
    if names is None:
        names = list(TASKS)
    if not set(names)<=TASKS.keys():
        raise ValueError("Unknown source witness path")
    if workers==1:
        return dict(map(export_task,names))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return dict(pool.map(export_task,names,chunksize=8))


def box_rows(fixed, box, sources, exports, degree):
    return ([*fixed,head_row(box,degree),
             *((exports[s].coefficients(degree),exports[s].constant) for s in sources)],
            [exports[s].head for s in sources])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",type=Path,required=True)
    parser.add_argument("--archive",type=Path,default=RECEIPT)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--interval",type=Fraction,nargs=2)
    parser.add_argument("--upper-anchor",type=Fraction,action="append",default=[],
                        help="Add a stability comparison conditional on a rightmost contact")
    parser.add_argument("--degree",type=int,default=32)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--sources",type=int,default=8)
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None) or args.workers<1 or args.sources<1:
        parser.error("Choose --generate or --verify with positive worker and source counts")
    if (args.interval is None)!=(args.verify is not None):
        parser.error("Specify --interval for generation; replay reads the retained interval")
    if args.verify is not None and args.upper_anchor:
        parser.error("Replay reads conditional upper anchors from the retained receipt")
    ctx.prec = PRECISION
    parent_data,archive_data = args.resume.read_bytes(),args.archive.read_bytes()
    parent,archive = json.loads(parent_data),json.loads(
        lzma.decompress(archive_data) if args.archive.suffix==".xz" else archive_data)
    if parent["correlation"]!="3/4" or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected the frozen three-quarter linear-coordinate frontier")
    boxes = {path_id(entry["path"]):box_of(entry) for entry in parent["frontier"]}
    if len(boxes)!=len(parent["frontier"]):
        raise ValueError("Repeated retained moment path")
    fingerprints = {"resume_sha256":sha256(parent_data).hexdigest(),
                    "archive_sha256":sha256(archive_data).hexdigest()}
    if args.generate is not None:
        interval = list(map(str,args.interval))
        endpoints = args.interval
        degree = args.degree
        conditional = args.upper_anchor
        fixed = contact_rows(*endpoints,degree,conditional)
        center = sum(endpoints)/2
        nominal = contact_rows(center,center,degree)[:3]+fixed[3:]
        exports = exports_for(archive,None,args.workers)
        names = list(exports)
        ranked = rank_sources(nominal,names,exports,list(boxes.values()),degree,args.sources)
        exclusions = []
        for (path,box),ids in zip(boxes.items(),ranked,strict=True):
            sources = [names[i] for i in ids]
            rows,heads = box_rows(fixed,box,sources,exports,degree)
            dual = propose(nominal[:3]+rows[3:],box,heads)
            if dual is not None and separation(rows,box,heads,dual,endpoints)>0:
                base = len(fixed)+1
                active = [(s,y) for s,y in zip(sources,dual[base:],strict=True) if y]
                exclusions.append({"path":path,"sources":[s for s,_ in active],
                                   "dual":dual[:base]+[y for _,y in active]})
        output = {**fingerprints,"interval":interval,"degree":degree,"exclusions":exclusions}
        if conditional:
            output["upper_anchors"] = list(map(str,conditional))
        args.generate.write_text(json.dumps(output,separators=(",",":"))+"\n")
    else:
        output = json.loads(args.verify.read_text())
        if any(output[k]!=v for k,v in fingerprints.items()):
            raise ValueError("Spectral export manifest belongs to a different source or frontier")
        interval,degree,exclusions = (output[k] for k in ("interval","degree","exclusions"))
        endpoints = list(map(Fraction,interval))
        conditional = list(map(Fraction,output.get("upper_anchors",[])))
        fixed = contact_rows(*endpoints,degree,conditional)
        names = sorted({s for row in exclusions for s in row["sources"]})
        exports = exports_for(archive,names,args.workers)
    seen,bounds = set(),[]
    for row in exclusions:
        path,sources = row["path"],row["sources"]
        if path not in boxes or path in seen or len(set(sources))!=len(sources):
            raise ValueError("Unknown or repeated retained moment path or sources")
        seen.add(path)
        box = boxes[path]
        rows,heads = box_rows(fixed,box,sources,exports,degree)
        result = separation(rows,box,heads,row["dual"],endpoints)
        if result<=0:
            raise ValueError("A retained spectral witness has no exact separation")
        bounds.append(result)
    summary = {"interval":interval,"excluded_boxes":len(bounds),"tested_boxes":len(boxes),
               "minimum_margin":str(float(min(bounds))) if bounds else None}
    if conditional:
        summary["conditional_upper_anchors"] = list(map(str,conditional))
    print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":
    main()
