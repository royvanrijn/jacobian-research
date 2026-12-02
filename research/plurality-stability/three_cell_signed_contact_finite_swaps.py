"""Midpoint pilot for balanced finite swaps in the actual-rate signed model."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx
import numpy as np
from scipy import sparse

import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_coupled import (
    Affine, HERMITE_DEGREES, PAIRS, arbq, constant, dot,
)
import three_cell_signed_contact_shared_head as shared
import three_cell_signed_contact_winner_transport as transport


def solve(problem, psd_rows=()):
    import clarabel

    indices, columns, entries = [], [], []
    rows = [*problem.rows(), *psd_rows]
    offsets = np.zeros(len(rows))
    for k, row in enumerate(rows):
        for j, coefficient in row.coefficients.items():
            value = float(coefficient.mid())
            if j < 0:
                offsets[k] = value
            else:
                indices.append(k)
                columns.append(j)
                entries.append(-value)
    p = problem.variables
    matrix = sparse.csc_matrix((entries, (indices, columns)), shape=(len(rows), p))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    if psd_rows:
        cones.append(clarabel.PSDTriangleConeT(10))
    settings = clarabel.DefaultSettings()
    settings.verbose, settings.max_threads, settings.time_limit = False, 1, 25.
    settings.max_iter = 250
    result = clarabel.DefaultSolver(sparse.csc_matrix((p, p)), np.zeros(p), matrix,
                                    offsets, cones, settings).solve()
    return result, dict(status=str(result.status), residuals=[result.r_prim, result.r_dual])


def value(x, primal):
    return sum(float(c.mid()) if j < 0 else float(c.mid())*primal[j]
               for j, c in x.coefficients.items())


def midpoint(arr, primal):
    return np.array([value(x, primal) for x in arr.ravel()]).reshape(arr.shape)


def build(box, rate, lifted, winner=True):
    pair_weights = []
    pair_rows = transport.pair_rows

    def capture_pairs(problem, *args):
        offset = problem.variables
        result = pair_rows(problem, *args)
        pair_weights.extend(tuple(Affine({offset + j*(transport.DEGREE+1) + i: arb(1)})
                                  for i in range(2)) for j in range(len(PAIRS)))
        return result

    with patch.object(transport, "pair_rows", capture_pairs):
        data = transport.transported_model(box, SETUP, rate)
    problem, grid, head, bounds, coordinates, mass, deviation, residual, size = data
    matrices = []
    if lifted:
        lift = shared.HeadLift(problem, coordinates, box)
        lift.coordinate_products()
        lift.spectral_rows(head, pair_weights)
        shared.geometry(problem, head, coordinates, lift, include_products=True)
        matrices = lift.psd_rows()
    else:
        shared.geometry(problem, head, coordinates, None, include_products=False)
    if winner:
        transport.winner_rows(problem, grid, head, bounds, coordinates, box, mass,
                              deviation, residual, size, rate)
    return data, matrices


def probes(data, primal, rate, max_swaps, nonnegative_gap=False):
    _, grid, head, _, _, m, d, z, _ = data
    n = len(grid.mass)
    means = np.array([[float(x.mid()) for x in row] for row in grid.features[:, 1:]])
    weights = np.array([float(rate**k) for k in HERMITE_DEGREES])
    masses = midpoint(m, primal)
    deviations = midpoint(d, primal)
    moments = masses[:, :, None]*means[:, None, :]+deviations
    residual = midpoint(z, primal)
    score = moments @ (midpoint(head, primal)*weights).T + residual
    results = []
    panel_mass = [float(p.mid()) for p in grid.mass]
    for c, e, (i, j) in product(range(n), range(n), PAIRS):
        a,b = masses[c,i], masses[e,j]
        if min(a,b)<1e-4:
            continue
        vector = b*moments[c,i]-a*moments[e,j]
        left = b*(score[c,i,i]-score[c,i,j])+a*(score[e,j,j]-score[e,j,i])
        energy = weights@np.square(vector)
        right = energy/max(a,b)
        if nonnegative_gap and left < 1e-10:
            continue
        fixed_right = energy/max(panel_mass[c],panel_mass[e])
        results.append((right-left, (c,i,e,j), float(left), float(right), float(fixed_right)))
    return sorted(results, reverse=True)[:max_swaps]


def interval(expression, variables):
    region = arb(0)
    for index, coefficient in expression.coefficients.items():
        region += coefficient if index < 0 else coefficient*variables[index]
    return region


def envelope(problem, left, right, lb, rb):
    """Add an exact-product-compatible McCormick auxiliary."""
    l,h = lb.lower(),lb.upper()
    a,b = rb.lower(),rb.upper()
    w = problem.new(1)[0]
    problem.positive(w-right*l-left*a+constant(l*a),
                     w-right*h-left*b+constant(h*b),
                     right*h+left*a-constant(h*a)-w,
                     right*l+left*b-constant(l*b)-w)
    return w


class SwapRows:
    def __init__(self, data, rate, mass_bounds, head_box, narrow=None):
        self.problem, self.grid, self.head, self.bounds, x, self.m, self.d, self.z, _ = data
        self.rates = [arbq(rate**k) for k in HERMITE_DEGREES]
        self.mass_bounds = mass_bounds
        self.narrow = narrow
        self.head_box = {next(iter(expr.coefficients)):arbq(lo).union(arbq(hi))
                         for expr,(lo,hi) in zip(x,head_box,strict=True)}
        self.scores = {}
        self.means = self.grid.features[:, 1:]
        self.covariances = self.grid.feature_covariance[:, 1:, 1:]

    def dev_bound(self, panel, label, mode):
        mass = self.mass_bounds[panel,label]
        p = self.grid.mass[panel].upper()
        q = min(p/2, mass.upper()) if mass.lower() < p/2 else mass.lower()
        cap = (self.covariances[panel,mode,mode]*q*(p-q)).sqrt().upper()
        radius = (-cap).union(cap)
        if self.narrow is None:
            return radius
        target,tolerance = self.narrow
        center = arb(value(self.d[panel,label,mode],target))
        fitted = (center-tolerance).union(center+tolerance)
        return radius.intersection(fitted)

    def score(self, panel, label, other):
        key = panel,label,other
        if key in self.scores:
            return self.scores[key]
        piece = self.m[panel,label]
        mass = self.mass_bounds[panel,label]
        score = self.z[panel,label,label]-self.z[panel,label,other]
        for k,r in enumerate(self.rates):
            mean = self.means[panel,k]
            dev = self.d[panel,label,k]
            mu = piece*mean + dev
            interval_mu = mass*mean+self.dev_bound(panel,label,k)
            contrast = self.head[label,k]-self.head[other,k]
            interval_contrast = interval(contrast,self.head_box)
            score += envelope(self.problem,contrast,mu,interval_contrast,interval_mu)*r
        self.problem.positive(piece-score,piece+score)
        lo,hi = -mass.upper(),mass.upper()
        if self.narrow is not None:
            target,tolerance = self.narrow
            z = self.z[panel,label,label]-self.z[panel,label,other]
            indices = set(j for j in z.coefficients if j >= 0)
            z_bound = interval(z,{j:(arb(target[j])-tolerance).union(arb(target[j])+tolerance)
                                  for j in indices})
            score_bound = z_bound
            for k,r in enumerate(self.rates):
                mu = mass*self.means[panel,k]+self.dev_bound(panel,label,k)
                contrast = self.head[label,k]-self.head[other,k]
                score_bound += r*mu*interval(contrast,self.head_box)
            lo,hi = max(lo,score_bound.lower()),min(hi,score_bound.upper())
        self.scores[key] = score,lo.union(hi)
        return self.scores[key]

    def add(self, c, i, e, j, finite=True):
        problem = self.problem
        left,right = self.m[c,i],self.m[e,j]
        left_mass,right_mass = self.mass_bounds[c,i],self.mass_bounds[e,j]
        b_a = envelope(problem,left,right,left_mass,right_mass)
        s_left,sb_left = self.score(c,i,j)
        s_right,sb_right = self.score(e,j,i)
        gap = (envelope(problem,right,s_left,right_mass,sb_left)
               +envelope(problem,left,s_right,left_mass,sb_right))
        if not finite:
            problem.positive(gap)
            return
        contrast = []
        panel_cap = max(self.grid.mass[c].upper(), self.grid.mass[e].upper())
        for k,r in enumerate(self.rates):
            b_d = envelope(problem,right,self.d[c,i,k],right_mass,self.dev_bound(c,i,k))
            a_d = envelope(problem,left,self.d[e,j,k],left_mass,self.dev_bound(e,j,k))
            delta = b_a*(self.means[c,k]-self.means[e,k])+b_d-a_d
            contrast.append(delta*r.sqrt())
        problem.energy(contrast,gap,constant(panel_cap))
        if left_mass.lower() >= right_mass.upper():
            problem.energy(contrast,gap,left)
        elif right_mass.lower() >= left_mass.upper():
            problem.energy(contrast,gap,right)
        else:
            problem.energy(contrast,gap,left+right)


def solved(result):
    return str(result.status) in transport.FEASIBLE


def box_pin(data, box, primal, tolerance):
    problem, _, _, _, x, _, _, _, _ = data
    for j in range(problem.variables):
        t = arb(primal[j])
        y = Affine({j:arb(1)})
        problem.positive(y-constant(t-arbq(tolerance)), constant(t+arbq(tolerance))-y)
    return tuple((max(lo,Fraction(float(value(t,primal)))-tolerance),
                  min(hi,Fraction(float(value(t,primal)))+tolerance))
                 for t,(lo,hi) in zip(x,box,strict=True))


def trial(spec):
    path,rate,mode = spec
    box = signed.path_box(path) if path != "simplex" else transport.simplex_box(COORDINATES)
    if mode == "contracted":
        contracted = exact.contract(box)
        if contracted is None:
            return dict(path=path,rate=str(rate),mode=mode,status="EmptyContractedBox")
        box,_ = contracted
    try:
        data,matrices = build(box,rate,lifted=mode=="lifted")
    except ValueError as exc:
        if str(exc) != "Empty retained head interval":
            raise
        return dict(path=path,rate=str(rate),mode=mode,status="EmptyHeadInterval")
    result, report = solve(data[0],matrices)
    report.update(path=path,rate=str(rate),mode=mode)
    if not solved(result):
        return report

    report["best_total"] = probes(data,result.x,rate,1)
    ranked = probes(data,result.x,rate,12,nonnegative_gap=True)
    report["best_finite"] = ranked[:1]
    violated = [item for item in ranked if item[0]>1e-8]
    report["positive_gap_violations_in_top_twelve"] = len(violated)
    if not violated:
        return report
    grid, masses = data[1],data[5]

    for control in ("stationarity","finite"):
        recut,recut_matrices = build(box,rate,lifted=mode=="lifted")
        broad = np.array([arb(0).union(p.upper()) for p in grid.mass],dtype=object)
        add = SwapRows(recut,rate,np.repeat(broad[:,None],3,axis=1),box)
        for _,pair,*_ in violated:
            add.add(*pair,finite=control=="finite")
        new,new_report = solve(recut[0],recut_matrices)
        if solved(new):
            new_report["actual_top_swap"] = probes(recut,new.x,rate,1,nonnegative_gap=True)
        report["broad_"+control] = new_report

        # These tests cover only a small neighborhood of the displayed incumbent.
        pinned,pinned_matrices = build(box,rate,lifted=mode=="lifted")
        tolerance = Fraction(1,10**7)
        pinned_head = box_pin(pinned,box,result.x,tolerance)
        tight = []
        for p,row in zip(pinned[1].mass,pinned[5],strict=True):
            tight.extend(max(arb(0),arb(value(t,result.x))-arbq(tolerance)).union(
                min(p.upper(),arb(value(t,result.x))+arbq(tolerance))) for t in row)
        fitted = SwapRows(pinned,rate,np.array(tight,dtype=object).reshape(masses.shape),
                          pinned_head,narrow=(result.x,arbq(tolerance)))
        for _,pair,*_ in violated:
            fitted.add(*pair,finite=control=="finite")
        _, report["tight_"+control] = solve(pinned[0],pinned_matrices)
    return report


def main():
    import clarabel

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    ctx.prec = signed.PRECISION

    global SETUP, COORDINATES
    archive = signed.read_record(signed.RECEIPT)
    caps,data,_,whiten,local,reference = signed.prepare(archive,args.workers)
    SETUP = data,whiten,local,reference,caps
    COORDINATES = transport.coordinates_matrix()
    r = transport.RHO
    paths = shared.full_branch(transport.SURVIVOR,r,4)
    specs = list(product((*shared.ORIGINAL_LEAVES,"simplex"),(r,),("base","lifted")))
    specs.extend(product(paths,(r,),("contracted",)))
    specs.extend(product((transport.SURVIVOR,),transport.BAND,("base",)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {pool.submit(trial,spec):i for i,spec in enumerate(specs)}
        cases = [None]*len(jobs)
        for job in as_completed(jobs):
            case = job.result()
            cases[jobs[job]] = case
            print(case["path"],case["mode"],case["status"],case.get("best_finite"),flush=True)
    receipt = dict(assurance="floating-point midpoint screening", clarabel=clarabel.__version__,
                   cases=cases)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
