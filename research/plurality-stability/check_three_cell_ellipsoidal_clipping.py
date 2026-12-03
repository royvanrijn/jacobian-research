"""Directed polar under the residual ellipsoid at a fixed comparison row."""

from fractions import Fraction
import json
from pathlib import Path
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import lzma

from flint import arb,arb_mat
import numpy as np

import check_three_cell_flat_row_spectral as flat
import check_three_cell_full_row_two_modes as previous

base=flat.base
base.ctx.prec=base.cc10.PRECISION

def inner(x,y): return (x.transpose()*y)[0,0]

def rate_state(rate,record,propose):
    band=base.cubic.BAND
    angular=base.cc10.proof.spent.sharp_moments(band.mode_order)
    rho=base.enclose(rate)
    d,k,beta,_,row,modes,tail=flat.flat_parts(
        rho,rate,rate,angular,base.cubic.ROWS,base.cc10.INITIAL_GAIN,Fraction(0))
    tt,uu,ww=flat.FlatRowQuadrature(2048,flat.RADIUS,2*band.mode_order).radial_moments(d,k,beta,row)
    roots=[x.sqrt() for x in modes]
    gram=base.restricted.centered_gram(modes,tt,uu,ww)
    n=len(modes)
    denominator = 2**44
    if propose:
        mid = np.array([[float(gram[i,j].mid()) for j in range(n)] for i in range(n)])
        values,directions = np.linalg.eigh(mid)
        record["eigen_trial"] = [round(denominator*float(x)) for x in directions[:,-1]]
        record["eigen_guess"] = round(denominator*float(values[-1]))
    if len(record["eigen_trial"]) != n:
        raise ValueError("Incomplete physical trial")
    u = arb_mat(n,1,[arb(x)/denominator for x in record["eigen_trial"]])
    image=gram*u
    N=inner(u,image)
    profile=[r*u[i,0] for i,r in enumerate(roots)]
    center=sum(x*b for x,b in zip(profile,uu,strict=True))/ww
    compressed,_=previous.compress(gram,u)
    cap=arb(24)/25 if rate==Fraction(29,40) else arb(11)/10
    threshold=2-tail
    matrix=arb_mat(n,n)
    for i in range(n): matrix[i,i]=cap
    assert previous.ldlt_margin(matrix-compressed)>0
    gap=threshold-cap
    assert gap>0
    lam=inner(image,image)/N
    assumed=arb(record["eigen_guess"])/denominator
    defect=image-assumed*u
    cross=(inner(defect,gram*defect)/N).upper().sqrt()
    budget=(lam-threshold+cross**2/gap).upper()
    for i in range(n): matrix[i,i]=threshold
    inverse_matrix=matrix-compressed
    mid = None
    if propose:
        mid = np.array([[float(inverse_matrix[i,j].mid()) for j in range(n)] for i in range(n)])
    return rho, row, roots,uu,ww,image,N,profile,center,threshold,gap,cross,budget,inverse_matrix,mid

def incomplete(x,n):
    exponential=(-x*x).exp()
    values=[exponential,arb.pi().sqrt()*x.erfc()/2+x*exponential]
    for j in range(2,n):
        values.append(arb(j)/2*values[j-2]+x**j*exponential)
    return values

def proof(record,propose=False):
    rate=Fraction(record['rate'])
    (rho,row,roots,uu,ww,image,N,profile,center,threshold,gap,cross,budget,matrix,mid)=rate_state(rate,record,propose)
    count=len(roots)
    width=Fraction(record['panel_width'])
    step=base.enclose(width)
    A=base.enclose(Fraction(record['amplitude']))
    D=1-rho**2
    one_third=arb(1)/3
    normal=record['normal']
    if record["direction"] == "sector":
        v = [x/arb(6).sqrt() for x in (2,-1,-1)]
    elif record["direction"] == "binary":
        v = [x/arb(2).sqrt() for x in (1,0,-1)]
    elif record["direction"] == "angle":
        tile, tiles = record["angle_bin"]
        if not (0 <= tile < tiles):
            raise ValueError("Invalid closed angle interval")
        arc_start, arc_end = (arb.pi()*i/(3*tiles) for i in (tile,tile+1))
        v = None
    else:
        raise ValueError("Unrecognized centered label direction")
    if rate != Fraction(29,40):
        raise ValueError("The retained directional comparison is at 29/40")
    wmom=[[arb(0) for _ in range(count)] for _ in range(3)]
    masses=[arb(0) for _ in range(3)]
    full_norm=arb(0)
    support=arb(0)
    for i,entry in enumerate(normal):
        if not any(entry): continue
        vector=[arb(c)/record['dyadic'] for c in entry]
        av=sum(vector)*one_third
        vector=[w-av for w in vector]
        l,r=i*step,(i+1)*step
        vals=[x-y for x,y in zip(incomplete(l,count),incomplete(r,count),strict=True)]
        mass=((-D*l**2).exp()-(-D*r**2).exp())/D
        if (i+1)*width<=flat.RADIUS:
            rowmass=sum(c*m for c,m in zip(row,vals[1:len(row)+1],strict=True))/4
        elif i*width>=flat.RADIUS:
            rowmass=base.enclose(flat.EXTERIOR_FLOOR)*mass
        else: raise ValueError('The radius boundary is not a panel boundary')
        full_norm+=sum(w*w for w in vector)*rowmass
        support+=max(w.upper() for w in vector)*rowmass
        for j,w in enumerate(vector):
            for m,val in enumerate(vals):
                wmom[j][m]+=w*val
            masses[j]+=mass*w
    modes=[(sum(a*b for a,b in zip(profile,ws,strict=True))-m*center)/N.sqrt()
           for ws,m in zip(wmom,masses,strict=True)]
    qnorm=(full_norm-sum(m*m for m in masses)/ww-sum(x*x for x in modes)).upper()
    assert qnorm>0
    second = arb(0)
    if propose:
        record["resolvent_trials"] = []
    for j,(ws,m,t) in enumerate(zip(wmom,masses,modes,strict=True)):
        b = arb_mat(count,1,[roots[l]*(w-m*uu[l]/ww)-t*image[l,0]/N.sqrt()
                             for l,w in enumerate(ws)])
        if propose:
            proposal = np.linalg.solve(mid,np.array([float(b[i,0].mid()) for i in range(count)]))
            record["resolvent_trials"].append([round(2**44*float(x)) for x in proposal])
        directions = record["resolvent_trials"][j]
        if len(directions)!=count:
            raise ValueError("Incomplete resolvent trial")
        q = arb_mat(count,1,[arb(x)/2**44 for x in directions])
        image_q = matrix*q
        rem = b-image_q
        second += (2*inner(b,q)-inner(q,image_q)+inner(rem,rem)/gap).upper()
    dual = (qnorm+second)/threshold
    if v is not None:
        direction = {"direction_radius": "1/200"}
        core = (sum(x*y for x,y in zip(modes,v,strict=True))
                -sum(x*x for x in modes).sqrt()/200)
    else:
        direction = {"angle_bin": record["angle_bin"]}
        a = (2*modes[0]-modes[1]-modes[2])/arb(6).sqrt()
        b = (modes[1]-modes[2])/arb(2).sqrt()
        angle = arc_start.union(arc_end)
        core = a*angle.cos()+b*angle.sin()
        if core > 0:
            core = min((a*x.cos()+b*x.sin()).lower() for x in (arc_start,arc_end))
    bound = core-support/A-cross*qnorm.sqrt()/gap-(dual*budget).sqrt()
    if not bound>0:
        raise ValueError("The fixed witness cannot rule out the proposed amplitudes")
    return {"direction":record["direction"],"rate":str(rate),
            "amplitude_cap":str(Fraction(record["amplitude"])),
            **direction,
            "rayleigh_margin_lower":str(gap.lower()),
            "trial_cross_norm_upper":str(cross.upper()),
            "resolvent_dual_upper":str(dual.upper()),
            "necessary_deficit_lower":str(bound.lower())}


RECEIPT = Path(__file__).with_name("three_cell_ellipsoidal_clipping_verification.json.xz")


def checked_record(pair):
    record, proposal = pair
    return record, proof(record,propose=proposal)


def angle_coverage(records):
    coverage = []
    bins = []
    for record in records:
        if record["direction"] != "angle":
            continue
        i,n = record["angle_bin"]
        if not (0 <= i < n and Fraction(record["amplitude"]) <= Fraction(101,400)):
            raise ValueError("An angle interval does not meet the uniform amplitude limit")
        bins.append((Fraction(i,n),Fraction(i+1,n)))
    for left,right in sorted(bins):
        if not coverage or left > coverage[-1][1]:
            coverage.append([left,right])
        else:
            coverage[-1][1] = max(right,coverage[-1][1])
    if coverage and coverage != [[Fraction(0),Fraction(1)]]:
        raise ValueError("The angular bins leave a gap in the ordered direction range")
    return [[str(x) for x in slab] for slab in coverage]


def evaluate(records,propose=False,workers=1):
    if not records or workers < 1:
        raise ValueError("Nonempty witness data and a positive worker count are required")
    coverage = angle_coverage(records)
    if workers == 1:
        evidence = [proof(record,propose=propose) for record in records]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            checked = list(pool.map(checked_record,((record,propose) for record in records)))
        records,evidence = map(list,zip(*checked,strict=True))
    paths = (Path(flat.__file__), Path(previous.__file__), Path(base.__file__))
    pins = flat.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}
    return {"source_sha256":pins,"records":records,"evidence":evidence,
            "angle_coverage":coverage}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    mode.add_argument("--propose", nargs="+", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.verify:
        original = json.loads(lzma.decompress(args.verify.read_bytes()))
        observed = evaluate(original["records"],workers=args.workers)
        if observed != original:
            raise ValueError("The ellipsoidal clipping replay differs from the receipt")
    elif args.output:
        observed = evaluate([json.loads(path.read_bytes()) for path in args.propose],propose=True,workers=args.workers)
        args.output.write_bytes(lzma.compress(json.dumps(observed,indent=2).encode()))
    else:
        parser.error("--propose requires --output")
    print(json.dumps(observed["evidence"],indent=2))


if __name__=="__main__":
    main()
