"""Numerical pilot for shared signed-cone winner constraints on a correlation band."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random
from unittest.mock import patch

from flint import arb, ctx
import numpy as np
from scipy import sparse

import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_coupled import (
    Affine, ConicRows, HERMITE_DEGREES, PAIRS, RHO, arbq, constant, dot, head_rows,
)
from check_three_cell_signed_contact_global import PRICE_BOUNDS
from three_cell_signed_contact_assignment import simplex_moments


TOPIC = Path(__file__).resolve().parent
SURVIVOR = "01112101102051317101102000"
INTERPOLATION = TOPIC / "three_cell_signed_contact_signed_transfer_interpolation_verification.json.xz"
BAND = (Fraction(749,1000),Fraction(751,1000))
DEGREE = 48
SEED = 611
DEPTHS = (13,15,16,17,18,19,20,21,22)
FEASIBLE = {"Solved","AlmostSolved"}


def transported_model(box, setup, rate):
    """Reuse the directed assembly and capture its variables on this build."""
    inputs = []
    pair_charge = []
    existing_model,existing_residual = signed.model,signed.residual_rows

    def capture_winner(*args):
        inputs.extend(args)

    def capture_residual(*args):
        pair_charge.append(args[4])
        return existing_residual(*args)

    def model_with_head_size(*args, **kwargs):
        return existing_model(*args, **kwargs, winner=True)

    with (patch.object(signed,"model",model_with_head_size),
          patch.object(signed,"winner_rows",capture_winner),
          patch.object(signed,"residual_rows",capture_residual)):
        problem = signed.parametric_model(box,*setup,rate,DEGREE)
    _,grid,head,bounds,coordinates,_,m,d,z,size = inputs
    transported = pair_rows(problem,head,bounds,m,z,pair_charge[0],rate)
    return problem,grid,head,bounds,coordinates,m,d,transported,size


def pair_rows(problem, head, bounds, m, z, pair_charge, rate):
    """Couple pair spectra to the common assigned slices and frozen residuals."""
    n = len(m)
    spectrum = problem.new(3,DEGREE+1)
    correction = problem.new(n,3,3)
    correction_charge = problem.new(3,n,3)
    frozen_overlap = z.sum(axis=0)
    corrected_overlap = correction.sum(axis=0)
    problem.eq(*correction.sum(axis=2).ravel(), *corrected_overlap.sum(axis=0),
               *(corrected_overlap[j,k]-corrected_overlap[k,j] for j,k in PAIRS))

    weights = [Affine({idx:arb(1)}) for idx in problem.spectrum_indices]
    problem.eq(*(sum(spectrum[:,j])-w*3 for j,w in enumerate(weights)))
    problem.positive(*spectrum.ravel())
    for i,j,k in spectrum.T:
        problem.soc(i+j,i-j,i+j-k)

    # Above degree two use T_r=(r/q)^3 T_q + (r-q)K.
    q = RHO
    scale = (rate/q)**3
    rates = range(3,DEGREE+1)
    frozen_coefficients = tuple(q**s for s in rates)
    correction_coefficients = tuple(
        rate**3 * sum(rate**(s-4-k)*q**k for k in range(s-3)) for s in rates
    )
    tail_mode = DEGREE+1
    assert (tail_mode-2)*max(q,rate) <= tail_mode-3
    frozen_max = q**tail_mode
    correction_max = rate**3*(tail_mode-3)*max(rate,q)**(tail_mode-4)

    for p,(j,k) in enumerate(PAIRS):
        rows = spectrum[p]
        problem.eq(sum(rows)-constant(Fraction(2,3)))
        for degree,cols in enumerate((slice(0,2),slice(2,5))):
            contrast = head[j,cols]-head[k,cols]
            lo = [a.lower() for a in bounds[j,cols,0]-bounds[k,cols,1]]
            hi = [a.upper() for a in bounds[j,cols,1]-bounds[k,cols,0]]
            chord = sum(x*(a+b)-constant(a*b) for x,a,b in zip(contrast,lo,hi,strict=True))
            problem.positive(chord-rows[degree])
            problem.energy(contrast,rows[degree],constant(1))

        for coefficients,ceiling,overlap,charge in (
            (frozen_coefficients,frozen_max,frozen_overlap,pair_charge[p]),
            (correction_coefficients,correction_max,corrected_overlap,correction_charge[p]),
        ):
            contrast = overlap[j,j]+overlap[k,k]-overlap[j,k]-overlap[k,j]
            tail = contrast-dot(coefficients,rows[2:-1])
            problem.positive(tail,rows[-1]*ceiling-tail)
            energy = dot((w*w for w in coefficients),rows[2:-1])+tail*ceiling
            problem.positive(energy-sum(charge.ravel()))
        for c,i in product(range(n),range(3)):
            b = correction[c,i,j]-correction[c,i,k]
            problem.energy([b],correction_charge[p,c,i],m[c,i])
    return z*scale+correction*(rate-q)


def winner_rows(problem, grid, head, bounds, coordinates, box, m, d, z, size, rate):
    """Apply the existing integrated winner envelopes at the actual rate."""
    n = len(grid.mass)
    lower_price,upper_price = PRICE_BOUNDS
    price = problem.new(3)
    slots = problem.new(n,3,3)
    problem.eq(sum(price),*slots.sum(axis=2).ravel())
    for i in range(3):
        problem.positive(price[i]-constant(lower_price),constant(upper_price)-price[i])
        problem.eq(*(slots[:,i,:].sum(axis=0)-price*Fraction(1,3)))
    truth = {next(iter(x.coefficients)):arbq(lo).union(arbq(hi))
             for x,(lo,hi) in zip(coordinates,box,strict=True)}
    rates = np.array([arbq(rate**k) for k in HERMITE_DEGREES],dtype=object)
    covariance = grid.feature_covariance[:,1:,1:]
    signs = np.array(list(product((-1,1),repeat=5)),dtype=object)
    for c in range(n):
        p = grid.mass[c]
        problem.eq(*(slots[c].sum(axis=0)-price*p))
        for i,k in product(range(3),repeat=2):
            mass,product_price = m[c,i],slots[c,i,k]
            low,high = constant(lower_price),constant(upper_price)
            problem.positive(product_price-mass*lower_price,
                             product_price-mass*upper_price-(price[k]-high)*p,
                             mass*upper_price-product_price,
                             mass*lower_price+(price[k]-low)*p-product_price)
            if i==k:
                continue
            left = rates*(bounds[i,:,0]-bounds[k,:,1])
            right = rates*(bounds[i,:,1]-bounds[k,:,0])
            left = np.array([x.lower() for x in left],dtype=object)
            right = np.array([x.upper() for x in right],dtype=object)
            center,radius = (left+right)/2,(right-left)/2
            corners = signs*radius
            spread = max((u@covariance[c]@u).upper() for u in corners).sqrt().upper()
            average = dot(grid.features[c,1:]*rates,head[i]-head[k])
            interval = sum((coefficient*truth[j] for j,coefficient
                            in average.coefficients.items()),arb(0))
            lo,hi = interval.lower(),interval.upper()
            row = (z[c,i,i]-z[c,i,k]+product_price-slots[c,i,i]
                   +dot(center,d[c,i])+size[c,i]*spread)
            problem.positive(row+mass*hi,row+mass*lo+(average-constant(lo))*p)
    return price


def inspect(problem, price, coordinates):
    """Solve midpoint data and retain diagnostic primal coordinates."""
    import clarabel

    ii,jj,v = [],[],[]
    b = np.zeros(len(problem.rows()))
    for k,row in enumerate(problem.rows()):
        for j,value in row.coefficients.items():
            value = float(value.mid())
            if j<0:
                b[k] = value
            else:
                ii.append(k)
                jj.append(j)
                v.append(-value)
    p = problem.variables
    matrix = sparse.csc_matrix((v,(ii,jj)),shape=(len(b),p))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    settings = clarabel.DefaultSettings()
    settings.verbose,settings.max_threads,settings.time_limit = False,1,25.
    result = clarabel.DefaultSolver(sparse.csc_matrix((p,p)),np.zeros(p),matrix,b,cones,settings).solve()
    report = dict(status=str(result.status),residuals=[result.r_prim,result.r_dual])
    if report["status"] in FEASIBLE:
        n = len(SETUP[0].grid.mass)
        slots = np.asarray(result.x[:n*3]).reshape(n,3)
        idx = problem.spectrum_indices
        x = result.x[idx[0]-9:idx[0]]
        heads = (coordinates@x).reshape(3,5)
        actual = np.array([np.sum(heads[:,:2]**2),np.sum(heads[:,2:]**2)])
        reported = np.array([result.x[j] for j in idx[:2]])
        all_e = [result.x[j] for j in problem.signed_spectrum]
        report.update(head_coordinates=x,first_weights=reported.tolist(),
                      head_secant_slack=(reported-actual).tolist(),
                      panel_mixed_area=float(np.sum(slots.sum(axis=1)-slots.max(axis=1))),
                      panel_masses=slots.tolist(),cross_mismatch=(sum(all_e[:-4])+all_e[-4])/2)
        if price is not None:
            report["price"] = [result.x[next(iter(y.coefficients))] for y in price]
    return report


def coordinates_matrix():
    instance = ConicRows()
    coordinates = instance.new(9)
    head,_ = head_rows(instance,coordinates,signed.ROOT)
    return np.array([[float(e.coefficients.get(j,arb(0)).mid()) for j in range(9)]
                     for e in head.ravel()])


def simplex_box(matrix):
    target = np.array([[float(x.mid()) for x in row] for row in simplex_moments()]).ravel()
    x,_,_,_ = np.linalg.lstsq(matrix,target,rcond=None)
    assert np.max(np.abs(matrix@x-target)) < 1e-10
    radius = Fraction(1,10**8)
    return tuple((Fraction(float(t))-radius,Fraction(float(t))+radius) for t in x)


def solve(args):
    kind,path,rate,variant,incumbent = args
    box = signed.path_box(path) if path!="simplex" else simplex_box(COORDINATES)
    if incumbent is not None:
        radius = Fraction(1,10**6)
        box = tuple((max(lo,Fraction(x)-radius),min(hi,Fraction(x)+radius))
                    for (lo,hi),x in zip(box,incumbent["head_coordinates"],strict=True))
    price = None
    if variant=="base":
        problem = signed.parametric_model(box,*SETUP,rate,DEGREE)
    else:
        problem,grid,head,bounds,x,m,d,z,size = transported_model(box,SETUP,rate)
        if kind=="pinned_panels":
            radius = Fraction(1,10**7)
            for x_i,value in zip(m.ravel(),np.array(incumbent["panel_masses"]).ravel(),strict=True):
                target = Fraction(float(value))
                problem.positive(x_i-constant(target-radius),constant(target+radius)-x_i)
        if variant=="winner":
            price = winner_rows(problem,grid,head,bounds,x,box,m,d,z,size,rate)
    report = inspect(problem,price,COORDINATES)
    report.update(kind=kind,path=path,rate=str(rate),variant=variant)
    return report


def selected_sample():
    _,frontier = signed.original_frontier(signed.frontier.RECEIPT,BAND)
    excluded = {w["path"] for w in signed.read_record(INTERPOLATION)["witnesses"]}
    rng = random.Random(SEED)
    sample = [SURVIVOR]
    for depth in DEPTHS:
        choices = [path for path,entry in frontier.items()
                   if entry["d3_representative"] and len(path)==2*depth
                   and path not in excluded and path!=SURVIVOR]
        sample.append(rng.choice(choices))
    return sample


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def compact(rows):
    return [{k:v for k,v in row.items() if k not in ("panel_masses","head_coordinates")}
            for row in rows]


def main():
    import clarabel

    global SETUP,COORDINATES
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    ctx.prec = signed.PRECISION
    archive = signed.read_record(signed.RECEIPT)
    caps,data,_,whiten,local,reference = signed.prepare(archive,args.workers)
    SETUP = data,whiten,local,reference,caps
    COORDINATES = coordinates_matrix()
    sample = selected_sample()
    principal = [("principal",path,rate,variant,None)
                 for path,rate,variant in product(
                     (SURVIVOR,"simplex"),(*BAND,RHO),("base","pair","winner"))]
    sample_jobs = [("sample",path,RHO,variant,None)
                   for path,variant in product(sample,("base","pair","winner"))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        first = list(pool.map(solve,principal+sample_jobs))
        incumbents = [row for row in first if row["kind"]=="sample" and row["variant"]=="pair"
                      and row["status"] in FEASIBLE]
        pin_jobs = [(kind,row["path"],RHO,variant,row)
                    for row,(kind,variant) in product(
                        incumbents,(("pinned_head","pair"),("pinned_head","winner"),
                                    ("pinned_panels","pair"),("pinned_panels","winner")))]
        pinned = list(pool.map(solve,pin_jobs))
    output = {"solver":f"Clarabel {clarabel.__version__}", "seed":SEED, "degree":DEGREE,
              "band":[str(r) for r in BAND], "sample":sample,
              "sources":{path.name:digest(path) for path in
                         (signed.RECEIPT,signed.frontier.RECEIPT,INTERPOLATION)},
              "principal":compact(first[:len(principal)]),
              "sample_tests":compact(first[len(principal):]),"pinned_tests":compact(pinned)}
    args.output.write_text(json.dumps(output,separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
