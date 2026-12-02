"""Replay fresh right-contact cone rays with a fixed spatial kernel."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_signed_contact_coupled as frozen
from check_three_cell_signed_contact_band import simplex_values
from check_three_cell_signed_contact_reuse import HeadBound


RECEIPT = Path(__file__).with_name("three_cell_signed_contact_parametric_cone_verification.json.xz")
MASS = Fraction(2, 3)


def spectrum_model(box, data, whiten, rate, degree, anchors):
    problem = frozen.model(box,data,whiten)
    zero = frozen.constant(0)
    problem.equalities[problem.contact_equality] = zero
    problem.inequalities[problem.contact_slope] = zero
    problem.inequalities[problem.first_weight_floor] = zero

    cutoff = frozen.DEGREE
    first = problem.weight_indices[0]
    old = tuple(frozen.Affine({i:arb(1)}) for i in range(first,first+cutoff+4))
    fine = tuple(problem.new(degree-cutoff+1))
    weights = (*old[:cutoff],*fine[:-1])
    tail = fine[-1]
    problem.spectrum_indices = tuple(next(iter(w.coefficients)) for w in (*weights,tail))
    problem.eq(old[-4]-sum(fine))
    problem.positive(*fine)
    r0 = frozen.RHO
    beyond = range(cutoff+1,degree+1)
    for coarse,coefficients,ceiling in (
        (old[-3],(r0**m for m in beyond),r0**(degree+1)),
        (old[-2],(r0**(2*m) for m in beyond),r0**(2*(degree+1))),
        (old[-1],(m*r0**m for m in beyond),(degree+1)*r0**(degree+1)),
    ):
        residual = coarse-frozen.dot(coefficients,fine[:-1])
        problem.positive(residual,tail*ceiling-residual)

    modes = range(1,degree+1)
    st,sp,_ = simplex_values(rate)
    value = frozen.dot((rate**m for m in modes),weights)
    target = frozen.constant(st-arb(1)/3)
    scaled = frozen.dot((m*rate**m for m in modes),weights)
    start = len(problem.inequalities)
    problem.target_rows = tuple(range(start,start+4))
    problem.positive(target-value,value+tail*rate**(degree+1)-target,
                     frozen.constant(frozen.arbq(rate)*sp)-scaled,
                     weights[0]-frozen.constant(2*(st-arb(1)/3)/frozen.arbq(rate)-sp))
    for anchor in (*frozen.ANCHORS,*anchors):
        stability,_,_ = simplex_values(anchor)
        value = frozen.dot((anchor**m for m in modes),weights)
        problem.positive(frozen.constant(stability-arb(1)/3)-value)
    return problem


def derivative_bound(box, interval, degree, multipliers):
    left,right = interval
    rate = frozen.arbq(left).union(frozen.arbq(right))
    st,sp,spp = simplex_values(rate)
    cp = 2*(sp*rate-(st-arb(1)/3))/(rate*rate)-spp
    a,b,s,f = multipliers
    constant = (a-b)*sp+s*(sp+rate*spp)-f*cp
    coefficients = [((b-a)*m-s*m*m)*rate**(m-1) for m in range(1,degree+1)]
    coefficients.append(b*(degree+1)*rate**degree)
    signed_bounds = []
    for sign in (-1,1):
        upper = [frozen.exact_endpoint((sign*x).upper()) for x in coefficients]
        remaining = max(upper[2:])
        # W1 and W2 are quadratic functions of the same head in this box.
        head = HeadBound(Fraction(0),(Fraction(0),)*9,
                         upper[0]-remaining,upper[1]-remaining).upper(box)
        signed_bounds.append((sign*constant+frozen.arbq(MASS*remaining+head)).upper())
    return max(signed_bounds)


def band_bound(problem, box, interval, degree, ray):
    offset,defect = frozen.dual_affine(problem,ray)
    spectral = set(problem.spectrum_indices)
    offset += sum(x.abs_upper() for i,x in enumerate(defect) if i not in spectral)
    offset += frozen.arbq(MASS)*max(defect[i].upper() for i in spectral)
    left,right = interval
    if left!=right:
        q = len(problem.equalities)
        weights = tuple(ray[q+i] for i in problem.target_rows)
        offset += frozen.arbq((right-left)/2)*derivative_bound(box,interval,degree,weights)
    return (offset/frozen.UNIT).upper()


def check_settings(interval, degree, anchors):
    left,right = interval
    if not 0<left<=right<1 or type(degree) is not int or degree<frozen.DEGREE:
        raise ValueError("Invalid correlation band or spectral cutoff")
    if len(set(anchors))!=len(anchors) or any(not right<a<1 for a in anchors):
        raise ValueError("Conditional upper anchors must be distinct and lie above the band and below one")


def search_band(band, boxes, data, whiten, generate):
    interval = tuple(map(Fraction,band["interval"]))
    degree = band["degree"]
    anchors = tuple(map(Fraction,band.get("upper_anchors",[])))
    check_settings(interval,degree,anchors)
    center = sum(interval)/2
    given = band.get("witnesses",[])
    paths = band["attempted"] if generate else [w["path"] for w in given]
    if len(set(paths))!=len(paths) or any(path not in boxes for path in paths):
        raise ValueError("Unknown or repeated moment path")
    rays = {w["path"]:w["ray"] for w in given}
    witnesses,margins = [],[]
    for path in paths:
        box = boxes[path]
        if len(box)!=9 or any(not -1<=lo<=hi<=1 for lo,hi in box):
            raise ValueError("The retained moment box must lie in the unit cube")
        problem = spectrum_model(box,data,whiten,center,degree,anchors)
        ray = frozen.numeric_ray(problem) if generate else rays[path]
        if ray is not None:
            bound = band_bound(problem,box,interval,degree,ray)
            if bound<0:
                witnesses.append({"path":path,"ray":ray})
                margins.append(bound)
                continue
        if not generate:
            raise ValueError("A retained cone witness has no directed separation")
    return witnesses,{"interval":band["interval"],"excluded_boxes":len(witnesses),
                      "least_negative_bound":max(margins).str(18) if margins else None}


def read_record(path, data):
    return json.loads(lzma.decompress(data) if path.suffix==".xz" else data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",type=Path,required=True)
    parser.add_argument("--archive",type=Path,default=frozen.RECEIPT)
    parser.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--interval",type=Fraction,nargs=2)
    parser.add_argument("--degree",type=int,default=48)
    parser.add_argument("--path",action="append",default=[])
    parser.add_argument("--upper-anchor",type=Fraction,action="append",default=[])
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None):
        parser.error("Choose generation or replay")
    if args.generate and (args.interval is None or not args.path):
        parser.error("Generation needs a correlation interval and moment paths")
    if args.verify and (args.interval is not None or args.path or args.upper_anchor):
        parser.error("Replay uses the settings and moment paths in the receipt")
    ctx.prec = frozen.PRECISION
    input_bytes,archive_bytes = args.resume.read_bytes(),args.archive.read_bytes()
    parent,archive = json.loads(input_bytes),read_record(args.archive,archive_bytes)
    if parent["correlation"]!="3/4" or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected the frozen three-quarter linear-coordinate frontier")
    boxes = {frozen.path_id(e["path"]):frozen.box_of(e) for e in parent["frontier"]}
    if len(boxes)!=len(parent["frontier"]):
        raise ValueError("Repeated moment path")
    block = next(b for b in archive["blocks"] if b.get("local") is True and b["bins"]==4)
    whitening = json.dumps(block["whitening"],separators=(",",":"))
    data,whiten = frozen.certificate_data(4,True,whitening)
    fingerprints = {"resume_sha256":sha256(input_bytes).hexdigest(),
                    "archive_sha256":sha256(archive_bytes).hexdigest()}
    if args.generate:
        band = {"interval":list(map(str,args.interval)),"degree":args.degree,
                "upper_anchors":list(map(str,args.upper_anchor)),"attempted":args.path}
        band["witnesses"],summary = search_band(band,boxes,data,whiten,True)
        output = json.dumps({**fingerprints,"bands":[band]},separators=(",",":"))+"\n"
        args.generate.write_bytes(lzma.compress(output.encode())
                                  if args.generate.suffix==".xz" else output.encode())
        print(json.dumps(summary,sort_keys=True))
    else:
        record = read_record(args.verify,args.verify.read_bytes())
        if any(record[key]!=value for key,value in fingerprints.items()):
            raise ValueError("Receipt uses a different box frontier or spatial archive")
        for band in record["bands"]:
            _,summary = search_band(band,boxes,data,whiten,False)
            print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":
    main()
