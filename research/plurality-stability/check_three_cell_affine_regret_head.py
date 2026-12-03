"""Propose and replay affine-regret spectral exclusions on planar moment boxes."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path

from flint import arb, ctx
import numpy as np

from check_three_cell_signed_contact_coupled import arbq, ConicRows, head_rows
from check_three_cell_signed_contact_high_band_subtrees import original_archive, RECEIPT as SPATIAL
from check_three_cell_signed_contact_high_centroid_lp import RECEIPT as CENTROID
from check_three_cell_signed_contact_signed_transfer import ROOT, original_frontier, read_record, box_of, path_box
from three_cell_signed_contact_assignment import simplex_moments

BAND=(Fraction(79,100),Fraction(91,100))
SCALES=[Fraction(i,100) for i in (50,60,67,73,77,80,83,88,92,95,97)]
ANGLES=[Fraction(0)]+[Fraction(sign,n) for n in (128,64,32,16,12,8,6,4)
                                                   for sign in (-1,1)]
POINT_DENOMINATOR=2**44
RECEIPT=Path(__file__).with_name("three_cell_affine_regret_head_verification.json.xz")


def coefficients():
    dummy=ConicRows()
    head,_=head_rows(dummy,dummy.new(9),ROOT)
    maps=np.array([[[value.coefficients.get(i,arb(0)) for i in range(9)]
                      for value in row] for row in head],dtype=object)
    target=np.array(simplex_moments(),dtype=object)
    weights=[sum(x*x for x in target[:,cols].ravel()) for cols in (slice(0,2),slice(2,5))]
    matrices=(maps[:,:2].reshape(6,9),maps[:,2:].reshape(9,9))
    return target,weights,matrices


def rotate(target,tangent):
    cosine=arbq((1-tangent*tangent)/(1+tangent*tangent))
    sine=arbq(2*tangent/(1+tangent*tangent))
    sqrt_two=arb(2).sqrt()
    rows=[]
    for x,y,xx,xy,yy in target:
        rows.append((cosine*x-sine*y,sine*x+cosine*y,
                     cosine**2*xx-sqrt_two*cosine*sine*xy+sine**2*yy,
                     sqrt_two*cosine*sine*(xx-yy)+(cosine**2-sine**2)*xy,
                     sine**2*xx+sqrt_two*cosine*sine*xy+cosine**2*yy))
    return np.array(rows,dtype=object)


def polynomial(data,scale,tangent):
    target,norms,maps=data
    transform=rotate(target,tangent)
    first,second=(transform[:,columns].ravel() for columns in (slice(0,2),slice(2,5)))
    k1=arbq(scale)*arbq(1-scale).sqrt()
    k2=arbq(scale)*k1
    linear=(maps[0].T@first)*(arb(8)/3-2*k1)-(maps[1].T@second)*(2*k2)
    const=(k1-arb(8)/3)*norms[0]+k2*norms[1]
    return k1,k2,linear,const


def tangent_lower(box,point,terms):
    k1,k2,v,c=terms
    x=np.array([arbq(Fraction(n,POINT_DENOMINATOR)) for n in point],dtype=object)
    a,b,d=x[:3]
    u,w=x[3:6],x[6:]
    f=c+sum(v*x)+k1*(a*a+2*b*b+d*d)*arb(3)/2+2*k2*sum(u*u+u*w+w*w)
    grad=v+np.r_[k1*np.array((3*a,6*b,3*d),dtype=object),2*k2*(2*u+w),2*k2*(u+2*w)]
    for gi,xi,(lo,hi) in zip(grad,x,box,strict=True):
        f+=min((gi*(arbq(lo)-xi)).lower(),(gi*(arbq(hi)-xi)).lower())
    return f.lower()


def propose(lo,hi,terms):
    k1,k2,v,c=terms
    x=np.empty_like(lo)
    x[:,:3]=np.clip(-v[:3]/(k1*np.array([3,6,3])),lo[:,:3],hi[:,:3])
    for j in range(3,6):
        ij=[j,j+3]
        lower,upper=lo[:,ij],hi[:,ij]
        coeff=v[ij]
        stationary=-np.array([[2,-1],[-1,2]])@coeff/(6*k2)
        candidates=[np.clip(stationary,lower,upper)]
        for bounds in (lower,upper):
            for constant_index in (0,1):
                free=1-constant_index
                point=np.empty_like(lower)
                point[:,constant_index]=bounds[:,constant_index]
                point[:,free]=np.clip(-(2*k2*point[:,constant_index]+coeff[free])/(4*k2),
                                     lower[:,free],upper[:,free])
                candidates.append(point)
        trial=np.stack(candidates,axis=1)
        u,w=trial[:,:,0],trial[:,:,1]
        objective=2*k2*(u*u+u*w+w*w)+trial@coeff
        x[:,ij]=trial[np.arange(len(x)),objective.argmin(axis=1)]
    a,b,d=x[:,:3].T
    u,w=x[:,3:6],x[:,6:]
    f=c+x@v+1.5*k1*(a*a+2*b*b+d*d)+2*k2*np.sum(u*u+u*w+w*w,axis=1)
    return x,f


def archive_inputs():
    root=original_archive("broad")
    sources=(root,SPATIAL,CENTROID)
    hashes={path.name:sha256(path.read_bytes()).hexdigest() for path in sources}
    _,entries=original_frontier(root,BAND)
    boxes={path:box_of(entry) for path,entry in entries.items() if entry["d3_representative"]}
    spatial=next(record for record in read_record(SPATIAL)["profiles"] if record["archive"]=="broad")
    covered=set(spatial["trees"])|set(read_record(CENTROID)["trees"])
    if not covered <= set(boxes):
        raise ValueError("A prior overlay does not match the broad archive")
    return boxes,covered,hashes


def scan(boxes,covered,data):
    paths=sorted(boxes)
    intervals=np.array([boxes[path] for path in paths],dtype=float)
    lo,hi=intervals[:,:,0],intervals[:,:,1]
    witnesses={}
    aligned={}
    for t,q in product(ANGLES,SCALES):
        exact=polynomial(data,q,t)
        k1,k2,v,c=exact
        floating=(float(k1.mid()),float(k2.mid()),np.array([float(w.mid()) for w in v]),float(c.mid()))
        points,margins=propose(lo,hi,floating)
        for i in np.flatnonzero(margins>1e-10):
            path=paths[i]
            if path in witnesses:
                continue
            point=np.rint(points[i]*POINT_DENOMINATOR).astype("int64").tolist()
            bound=tangent_lower(boxes[path],point,exact)
            if bound>0:
                witnesses[path]={"probe":str(q),"tangent_half_angle":str(t),
                                 "point":point}
                if t==0:
                    aligned[path]=bound
    return witnesses,{"original_representatives":len(boxes),"prior_exclusions":len(covered),
                      "aligned_flags":len(aligned),"aligned_new":len(set(aligned)-covered),
                      "rotated_only_flags":len(witnesses)-len(aligned),
                      "rotated_only_new":len(set(witnesses)-set(aligned)-covered),
                      "total_flags":len(witnesses),"total_new":len(set(witnesses)-covered),
                      "remaining":len(set(boxes)-covered-set(witnesses))}


def replay(boxes,covered,data,receipt):
    bounds=[]
    aligned=[]
    witnesses=receipt["witnesses"]
    if not set(witnesses) <= set(boxes):
        raise ValueError("A witness is outside the representative frontier")
    for path,witness in witnesses.items():
        if boxes[path] != path_box(path):
            raise ValueError("A witness does not identify its original-root box")
        probe=Fraction(witness["probe"])
        angle=Fraction(witness["tangent_half_angle"])
        if probe not in SCALES or angle not in ANGLES:
            raise ValueError("Unexpected smoothing or rotation probe")
        exact=polynomial(data,probe,angle)
        point=witness["point"]
        if len(point) != 9 or any(type(n) is not int for n in point):
            raise ValueError("Invalid dyadic tangent point")
        bound=tangent_lower(boxes[path],point,exact)
        if not bound > 0:
            raise ArithmeticError(f"The directed exclusion failed for {path}")
        bounds.append(bound)
        if angle == 0:
            aligned.append(path)
    if not bounds:
        raise ValueError("An exclusion receipt must contain a witness")
    summary=receipt["summary"]
    actual=(len(boxes),len(covered),len(aligned),len(set(aligned)-covered),
            len(witnesses)-len(aligned),len(set(witnesses)-set(aligned)-covered),len(witnesses),
            len(set(witnesses)-covered),len(set(boxes)-covered-set(witnesses)))
    expected=tuple(summary[key] for key in
            ("original_representatives","prior_exclusions","aligned_flags","aligned_new",
             "rotated_only_flags","rotated_only_new","total_flags","total_new","remaining"))
    if actual != expected:
        raise ValueError("The claimed coverage counts do not match the replay")
    print("minimum directed violation",min(bounds),flush=True)
    print(summary,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generate",type=Path)
    mode.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    args=parser.parse_args()
    ctx.prec=96
    boxes,covered,hashes=archive_inputs()
    data=coefficients()
    if args.generate is not None:
        witnesses,summary=scan(boxes,covered,data)
        result={"scope":"Pure geometric exclusion by the affine-regret Hermite cut",
                "band":list(map(str,BAND)),"sha256":hashes,"summary":summary,"witnesses":witnesses}
        args.generate.write_bytes(lzma.compress(json.dumps(result,sort_keys=True).encode()))
    else:
        result=json.loads(lzma.decompress(args.verify.read_bytes()))
    if result["sha256"] != hashes or tuple(map(Fraction,result["band"])) != BAND:
        raise ValueError("The receipt changes the archive or correlation band")
    replay(boxes,covered,data,result)


if __name__=="__main__":
    main()
