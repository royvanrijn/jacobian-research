"""Replay the frozen-rate spatial conic bounds on a correlation interval.

Each retained witness excludes its specified moment box for right contacts
throughout the interval. This does not lift inherited pointwise exclusions.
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

from check_three_cell_signed_contact_coupled import (
    PRECISION, RECEIPT, RHO, UNIT, arbq, box_of, certificate_data,
    dual_bound, exact_endpoint, model, path_id,
)


BAND_RECEIPT = Path(__file__).with_name("three_cell_signed_contact_band_verification.json")
FIRST_WEIGHT_FLOOR = Fraction(2473, 10000)


def simplex_values(rate):
    r = arbq(rate)
    a, b = (-r).acos(), (r/2).acos()
    u, v = 1-r*r, 1-r*r/4
    factor = 3/(2*arb.pi()**2)
    stability = arb(1)/3+factor*(a*a-b*b)/2
    prime = factor*(a/u.sqrt()+b/(2*v.sqrt()))
    second = factor*(1/u+a*r/(u*u.sqrt())-1/(4*v)+b*r/(8*v*v.sqrt()))
    return stability, prime, second


def peak_second_weight(rate):
    """The maximum of m(m-1) rate^(m-2) for integers m>=2."""
    m = max(2, (1+rate)//(1-rate)+1)
    return (m*(m-1)*arbq(rate)**(m-2)).upper()


def positive_affine_area(intercept, slope, length):
    """Integral of max(intercept+slope*t, 0) on [0,length]."""
    zero = Fraction(0)
    start, end = max(zero,intercept), max(zero,intercept+slope*length)
    return (end*end-start*start)/(2*slope) if slope else length*start


@dataclass(frozen=True)
class Band:
    left_shift: Fraction
    right_shift: Fraction
    first_weight_lower: arb
    triangle_upper: arb
    defect_second_lower: arb
    defect_second_upper: arb

    def charge(self, box, weights):
        """Upper bound on the negative of the sum of the three softened rows."""
        y_equal, y_slope, y_floor = weights
        h0, h1 = self.left_shift, self.right_shift
        w1_upper = min(self.triangle_upper, arbq(3*(
            max(v*v for v in box[0])+2*max(v*v for v in box[1])
            +max(v*v for v in box[2]))/2).upper())
        slope_upper = max(arb(0),(w1_upper-self.first_weight_lower).upper())
        a = y_slope*RHO
        # The integral remainder of the two contact rows has the joint
        # coefficient a+y_equal*u to the right, and a-y_equal*u to the
        # left. Positive and negative affine areas keep its sign exactly.
        d0 = min(arb(0),self.defect_second_lower)
        d1 = max(arb(0),self.defect_second_upper)
        costs = []
        for h in (h0,h1):
            leading = a+y_floor+y_equal*h
            z_cost = slope_upper*arbq(max(Fraction(0),-leading))
            signed = y_equal if h>=0 else -y_equal
            plus = arbq(positive_affine_area(a,signed,abs(h)))
            minus = arbq(positive_affine_area(-a,-signed,abs(h)))
            remainder = d1*plus-d0*minus if h>=0 else d1*minus-d0*plus
            costs.append((z_cost+remainder).upper())
        floor_cost = y_floor*(arbq(FIRST_WEIGHT_FLOOR)-self.first_weight_lower)
        return (max(costs)+floor_cost)/UNIT



def build_band(left, right):
    if not Fraction(0)<left<=RHO<=right<Fraction(1):
        raise ValueError("The band must contain the frozen rate and lie in (0,1)")
    su, pu, ddu = simplex_values(right)
    ddl = simplex_values(left)[2]
    first = (2*(su-arb(1)/3)/arbq(right)-pu).lower()
    lower = max(arb(0),first)
    second_a = ((arb(2)/3-lower)*peak_second_weight(right)).upper()
    return Band(left-RHO, right-RHO, first, (9/(8*arb.pi())).upper(),
                (ddl.lower()-second_a).lower(), ddu.upper())


def charged_bound(box, data, whiten, ray, band):
    if len(box)!=9 or any(not -1<=lo<=hi<=1 for lo,hi in box):
        raise ValueError("The frozen moment box must lie in the unit cube")
    # The true omitted scaled slope at 3/4 is at most 27/32 from
    # Parseval and max_m m(3/4)^m=81/64, even after softening its row.
    problem = model(box,data,whiten)
    bound = dual_bound(problem,ray)
    if not bound<0:
        raise ValueError("Frozen-rate witness fails its point certificate")
    q = len(problem.equalities)
    weights = (ray[problem.contact_equality], ray[q+problem.contact_slope],
               ray[q+problem.first_weight_floor])
    return (bound+band.charge(box,weights)).upper()


def check_task(index):
    path,box,bins,local,whitening,ray = TASKS[index]
    data, whiten = certificate_data(bins,local,whitening)
    return path, exact_endpoint(charged_bound(box,data,whiten,ray,BAND))


def replay(parent, archive, band, selected, workers):
    frontier = {path_id(entry["path"]):box_of(entry) for entry in parent["frontier"]}
    global TASKS, BAND
    TASKS, BAND = [], band
    seen = set()
    for block in archive["blocks"]:
        bins,local = block["bins"], block.get("local",False)
        if type(bins) is not int or bins not in (4,6) or type(local) is not bool or local and bins!=4:
            raise ValueError("Unsupported frozen-rate proof model")
        whitening = json.dumps(block["whitening"],separators=(",",":"))
        for witness in block["witnesses"]:
            path = witness["path"]
            if path in seen or path not in frontier:
                raise ValueError("Invalid or repeated frozen witness path")
            seen.add(path)
            if selected is None or path in selected:
                TASKS.append((path,frontier[path],bins,local,whitening,witness["ray"]))
    if selected is not None and not selected<=seen:
        raise ValueError("Unknown frozen witness path")
    if workers==1:
        return list(map(check_task,range(len(TASKS))))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(check_task,range(len(TASKS)),chunksize=8))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",required=True,type=Path)
    parser.add_argument("--archive",type=Path,default=RECEIPT)
    parser.add_argument("--band",nargs=2,type=Fraction)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--verify",type=Path,nargs="?",const=BAND_RECEIPT)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None) or args.workers<1 or (args.band is None)!=(args.verify is not None):
        parser.error("Choose --generate with two --band endpoints, or --verify")
    ctx.prec = PRECISION
    parent_bytes,point_bytes = args.resume.read_bytes(),args.archive.read_bytes()
    parent_digest,point_digest = sha256(parent_bytes).hexdigest(),sha256(point_bytes).hexdigest()
    parent = json.loads(parent_bytes)
    archive = json.loads(lzma.decompress(point_bytes) if args.archive.suffix==".xz" else point_bytes)
    if archive["parent_sha256"]!=parent_digest:
        raise ValueError("Point archive belongs to a different moment frontier")
    if parent["correlation"]!="3/4" or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected the frozen three-quarter linear-coordinate frontier")
    if args.generate:
        endpoints,selected = args.band,None
    else:
        stored = json.loads(args.verify.read_text())
        if stored["parent_sha256"]!=parent_digest or stored["point_archive_sha256"]!=point_digest:
            raise ValueError("Band manifest belongs to a different parent or point archive")
        endpoints = [Fraction(x) for x in stored["interval"]]
        selected = set(stored["paths"])
        if not selected or len(selected)!=len(stored["paths"]):
            raise ValueError("Band manifest has empty or repeated witness paths")
    intervals = replay(parent,archive,build_band(*endpoints),selected,args.workers)
    accepted = {path:bound for path,bound in intervals if bound<0}
    if selected is not None and set(accepted)!=selected:
        raise ValueError("At least one band witness has no directed separation")
    if args.generate:
        output = {"parent_sha256":parent_digest,"point_archive_sha256":point_digest,
                  "interval":[str(x) for x in endpoints],"paths":list(accepted)}
        args.generate.write_text(json.dumps(output,separators=(",",":"))+"\n")
    summary = {"interval":[str(x) for x in endpoints],"excluded_boxes":len(accepted),
               "worst_margin":arbq(max(accepted.values())).str(18) if accepted else None}
    print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":
    main()
