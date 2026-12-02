"""Floating-point assignment search using a common winner residual budget."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import warnings

from flint import arb, ctx
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import csr_matrix, vstack

from check_three_cell_signed_contact_global import ANCHORS, PRECISION, simplex_numbers
from three_cell_signed_contact_assignment import (
    ANCHOR_START, LOSS, MISMATCH, SCALED_SLOPE, AssignmentGrid,
)
from three_cell_signed_contact_stationary_numeric import pair_winner_rows, transport_margins


RHO = .75
ANCHOR_RATES = tuple(sorted((*ANCHORS, Fraction(9, 16))))
SHIFTS = np.arange(5)*RHO**3/4
PRICE_LOW, PRICE_HIGH = -.06, 1/12
EPS = 2e-8


def axis_map():
    """Map gauge entries and two quadratic rows to all label moments."""
    q = np.zeros((3, 5, 9))
    q[0, 0, 0] = q[0, 1, 1] = 1
    q[1, 0, 0] = q[1, 1, 1] = -.5
    q[1, 0, 1] = q[1, 1, 2] = np.sqrt(3)/2
    q[0, 2:, 3:6] = q[1, 2:, 6:] = np.eye(3)
    q[2] = -q[0]-q[1]
    return q


def lower(coeff, box):
    return np.maximum(coeff, 0) @ box[:, 0] + np.minimum(coeff, 0) @ box[:, 1]


def cone_cost(a, b):
    """Minimum squared correction needed for a label to win."""
    high, low = np.maximum(a, b), np.minimum(a, b)
    return np.where(high <= 0, 0., np.where(
        low <= high/2, high**2/2, (2/3)*(high**2+low**2-high*low)))


def price_gap_upper(lo, hi):
    """Maximize each difference over the centered price box."""
    labels = np.arange(3)
    remaining = (3-labels[:, None]-labels[None, :]) % 3
    total = lo[:, None]+hi[None, :]
    distance = np.maximum(0., np.maximum(-hi[remaining]-total, total+lo[remaining]))
    return hi[None, :]-lo[:, None]-distance


def simplex_stability(r):
    return 1/3+3*(np.arccos(-r)**2-np.arccos(r/2)**2)/(4*np.pi**2)


def simplex_weights(order):
    """Return the simplex Hermite masses through the requested degree."""
    # The odd coefficients of arcsin(x) and the even coefficients of
    # arcsin(x)^2 obey the same two-step recurrence.
    series = np.ones(order+1)
    for m in range(3, order+1):
        series[m] = series[m-2]*(m-2)**2/(m*(m-1))
    degrees = np.arange(order+1)
    half = .5**degrees
    weights = series*np.where(degrees % 2, 3*(1+half)/(4*np.pi), 3*(1-half)/(4*np.pi**2))
    weights[0] = 1/3
    return weights


class Model:
    def __init__(self, radials, angles, cutoff, degree, mode, *, spectral_tangents=9, spectral_links=True):
        ctx.prec = PRECISION
        grid = AssignmentGrid(radials, angles, cutoff, anchors=ANCHOR_RATES)
        _, weights, means = grid.midpoint_arrays()
        self.ref = np.array([[float(v.mid()) for v in row] for row in grid.reference_moments])
        self.mass = weights/weights.sum()
        self.means = means
        self.n, _, self.nf = means.shape
        self.mode = mode
        self.assign = 3*self.n
        self.head_start = self.assign+self.nf
        self.spec_start = self.head_start+9
        self.degrees = np.arange(1, degree+1)
        self.simplex_weights = simplex_weights(degree)
        self.spectral_tangents = spectral_tangents
        self.spectral_links = spectral_links
        self.spec_size = degree+4
        self.slack = self.spec_start+2*self.spec_size
        self.dim = self.slack+1
        self.axis = axis_map()
        self.stability, self.slope = (float(x.mid()) for x in simplex_numbers())
        self.anchors = {float(a): ANCHOR_START+i for i, a in enumerate(ANCHOR_RATES)}
        if mode == "range":
            self.low, self.high = tuple(np.array([
                [[float(getattr(x, side)()) for x in row] for row in panel] for panel in grid.features
            ]) for side in ("lower", "upper"))
        else:
            self.low = self.high = means
        self.simplex_gap = self.low[:, :, LOSS, None] - self.high[:, None, :, LOSS]
        self.reference_label = np.eye(3)[np.arange(self.n)//(radials*angles)]
        self.eq, self.eq_rhs = self.equalities()
        self.ub, self.ub_rhs = self.inequalities()
        self.objective = self.row()
        self.objective[self.slack] = 1

    def feature(self, index):
        return self.assign+index

    def row(self):
        return np.zeros(self.dim)

    def spectrum(self, transfer):
        start = self.spec_start+transfer*self.spec_size
        return slice(start, start+len(self.degrees)), start+len(self.degrees)

    def equalities(self):
        rows = np.zeros((self.n+22+4*self.spectral_links+(self.mode == "mean")*self.nf, self.dim))
        rhs = np.zeros(len(rows))
        for i, weight in enumerate(self.mass):
            rows[i, 3*i:3*i+3] = 1
            rhs[i] = weight
        j = self.n
        for label in range(3):
            rows[j, label:self.assign:3] = 1
            rhs[j] = 1/3
            j += 1
        if self.mode == "mean":
            rows[j:j+self.nf, :self.assign] = self.means.reshape(-1, self.nf).T
            rows[j:j+self.nf, self.assign:self.head_start] = -np.eye(self.nf)
            j += self.nf
        for k, direction in enumerate(self.axis.reshape(15, 9)):
            rows[j, self.feature(k)] = 1
            rows[j, self.head_start:self.spec_start] = -direction
            j += 1
        for transfer in (0, 1):
            weights, p = self.spectrum(transfer)
            # Tail coordinates are mass, r-energy, r^2-energy and scaled slope.
            rows[j, weights], rows[j, p] = 1, 1
            rows[j+1, weights], rows[j+1, p+1] = RHO**self.degrees, 1
            if transfer:
                rows[j, self.feature(MISMATCH)] = -2
                rows[j+1, self.feature(LOSS)] = -2
            else:
                rhs[j], rhs[j+1] = 2/3, self.stability-1/3
            j += 2
        if self.spectral_links:
            absolute, absolute_tail = self.spectrum(0)
            transfer, transfer_tail = self.spectrum(1)
            for k, sl in enumerate((slice(0, 2), slice(2, 5))):
                features = np.arange(15).reshape(3, 5)[:, sl].ravel()+self.assign
                ref = self.ref[:, sl].ravel()
                rows[j, features] = 2*ref
                rows[j, absolute.start+k], rows[j, transfer.start+k] = -1, 1
                rhs[j] = ref@ref
                j += 1
            anchor = RHO**2
            rows[j, absolute], rows[j, transfer] = -anchor**self.degrees, anchor**self.degrees
            rows[j, absolute_tail+2], rows[j, transfer_tail+2] = -1, 1
            rows[j, self.feature(self.anchors[anchor])] = -2
            rhs[j] = 1/3-simplex_stability(anchor)
            j += 1
            scaled = self.degrees*RHO**self.degrees
            rows[j, absolute], rows[j, transfer] = -scaled, scaled
            rows[j, absolute_tail+3], rows[j, transfer_tail+3] = -1, 1
            rows[j, self.feature(SCALED_SLOPE)] = -2
            rhs[j] = -self.slope
        return csr_matrix(rows), rhs

    def inequalities(self):
        rows, rhs = [], []

        def add(row, value=0.):
            rows.append(row)
            rhs.append(value+EPS)

        if self.mode == "range":
            for j in range(self.nf):
                row = self.row()
                row[:self.assign] = self.low[:, :, j].ravel()
                row[self.feature(j)] = -1
                add(row)
                row = self.row()
                row[:self.assign] = -self.high[:, :, j].ravel()
                row[self.feature(j)] = 1
                add(row)
        for transfer in (0, 1):
            weights, p = self.spectrum(transfer)
            cutoff = len(self.degrees)+1
            row = self.row()
            row[p+1], row[p] = 1, -RHO**cutoff
            add(row)
            row = self.row()
            row[p+2], row[p+1] = 1, -RHO**cutoff
            add(row)
            row = self.row()
            row[p+1], row[p+3] = cutoff, -1
            add(row)
            row = self.row()
            row[p+3], row[p] = 1, -cutoff*RHO**cutoff
            add(row)
            row = self.row()
            row[weights], row[p+3] = self.degrees*RHO**self.degrees, 1
            if transfer:
                row[self.feature(SCALED_SLOPE)] = -2
            add(row, 0. if transfer else self.slope)
            for anchor, index in self.anchors.items():
                row = self.row()
                row[weights] = anchor**self.degrees
                if anchor == RHO**2:
                    row[p+2] = 1
                if transfer:
                    row[self.feature(index)] = -2
                add(row, 0. if transfer else simplex_stability(anchor)-1/3)
        if self.spectral_tangents:
            absolute, _ = self.spectrum(0)
            transfer, _ = self.spectrum(1)
            grid = np.linspace(-1., 1., self.spectral_tangents)
            for k, m in enumerate(self.degrees):
                reference = self.simplex_weights[m]
                if reference <= 0.:
                    row = self.row()
                    row[absolute.start+k], row[transfer.start+k] = 1., -1.
                    add(row)
                    add(-row)
                    continue
                maximum = 9/(8*np.pi) if m == 1 else min(
                    2/3-2473/10000, (self.stability-1/3-RHO*2473/10000)/RHO**m)
                reach = np.sqrt(maximum/reference)
                slopes = np.unique(np.r_[grid*np.abs(grid)*reach, -1., 1.])
                # u = (W_m(f)+W_m(T)-W_m(e))/(2 W_m(T)).
                # W_m(f) >= W_m(T) u^2 implies every supporting tangent.
                for slope in slopes:
                    if slope:
                        row = self.row()
                        row[absolute.start+k], row[transfer.start+k] = slope-1, -slope
                        add(row, reference*slope*(slope-1))
        return csr_matrix(rows), np.array(rhs)

    def head(self, box, caps):
        lo, hi = lower(self.axis, box), -lower(-self.axis, box)
        return np.maximum(lo, caps[:, 0]), np.minimum(hi, caps[:, 1])

    def moment_rows(self, lo, hi):
        rows, rhs = [], []
        for transfer in (0, 1):
            weights, _ = self.spectrum(transfer)
            ref = self.ref if transfer else np.zeros((3, 5))
            for degree, sl in enumerate((slice(0, 2), slice(2, 5))):
                m = np.arange(15).reshape(3, 5)[:, sl].ravel()+self.assign
                left, right = lo[:, sl].ravel(), hi[:, sl].ravel()
                offset = ref[:, sl].ravel()
                row = self.row()
                row[m], row[weights.start+degree] = -(left+right-2*offset), 1
                rows.append(row)
                rhs.append((offset**2-left*right).sum()+EPS)
                for point in ((left+right)/2, np.clip(offset, left, right)):
                    row = self.row()
                    row[m], row[weights.start+degree] = 2*(point-offset), -1
                    rows.append(row)
                    rhs.append((point**2-offset**2).sum()+EPS)
        return rows, rhs

    def gap_lower(self, lo, hi, box, shift, transfer):
        h_lo, h_hi = self.low[:, 0, :5], self.high[:, 0, :5]
        score = RHO**np.array([1., 1., 2., 2., 2.])-shift
        ref = self.ref[None, :, :]-self.ref[:, None, :] if transfer else 0
        cl = ((lo[None, :, :]-hi[:, None, :]-ref)*score)[None, :, :, :]
        ch = ((hi[None, :, :]-lo[:, None, :]-ref)*score)[None, :, :, :]
        hl, hh = h_lo[:, None, None, :], h_hi[:, None, None, :]
        bound = np.minimum.reduce((hl*cl, hl*ch, hh*cl, hh*ch)).sum(axis=-1)
        if self.mode == "mean":
            directions = self.axis[None, :, :, :]-self.axis[:, None, :, :]
            coeff = np.einsum("nk,ijkd,k->nijd", h_lo, directions, score)
            exact_box = lower(coeff, box)
            if transfer:
                exact_box -= np.einsum("nk,ijk,k->nij", h_lo, ref, score)
            bound = np.maximum(bound, exact_box)
        if transfer:
            one = self.reference_label
            bound += self.simplex_gap-shift*(1+one[:, None, :]-one[:, :, None])
        else:
            bound -= shift
        return bound

    def winner_rows(self, gaps, prices, price_free=True):
        rows, rhs = [], []
        lo, hi = prices
        gap = price_gap_upper(lo, hi)
        price_norm = PRICE_LOW**2+PRICE_HIGH**2+(PRICE_LOW+PRICE_HIGH)**2
        labels = np.arange(3)
        for transfer, shift, g0 in gaps:
            weights, p = self.spectrum(transfer)
            for free in (False, True) if price_free else (False,):
                g = g0 if free else g0-gap
                costs = cone_cost(g[:, labels, (labels+1)%3], g[:, labels, (labels+2)%3])
                row = self.row()
                row[:self.assign] = costs.ravel()
                row[weights.start+2:weights.stop] = -(RHO**self.degrees[2:]-shift)**2
                row[p], row[p+1], row[p+2] = -shift**2, 2*shift, -1
                row[self.slack] = -1
                rows.append(row)
                rhs.append(EPS+(price_norm if free else 0.))
        return rows, rhs

    def lp(self, base, rhs, domains, winner, budget):
        inequalities = vstack((base, csr_matrix(winner)), format="csr") if len(winner) else base
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options")
            return linprog(self.objective, A_ub=inequalities, b_ub=np.r_[rhs, budget],
                           A_eq=self.eq, b_eq=self.eq_rhs, bounds=domains,
                           method="highs", options={"time_limit": 3., "threads": 1, "presolve": False})


    def test(self, box, caps, mode, price_splits, pair_budget=True):
        lo, hi = self.head(box, caps)
        if np.any(lo>hi):
            return "coordinate", 0., 0
        moment_rows, moment_rhs = self.moment_rows(lo, hi)
        base = vstack((self.ub, csr_matrix(moment_rows)), format="csr")
        rhs = np.r_[self.ub_rhs, moment_rhs]
        domains = ([(0, None)]*self.assign + list(map(tuple, np.c_[lo.ravel(), hi.ravel()]))
                   + [(None, None)]*(self.nf-15) + list(map(tuple, box))
                   + [(2473/10000, 9/(8*np.pi))] + [(0, None)]*(2*self.spec_size-1)
                   + ([(0, None)] if mode == "baseline" else [(None, None)]))
        shifts = SHIFTS if mode == "shifted" else [0.]
        gaps = [] if mode == "baseline" else [
            (transfer, shift, self.gap_lower(lo, hi, box, shift, transfer))
            for transfer in (0, 1) for shift in shifts
        ]
        def constraints(prices, *, price_free=True):
            rows, limits = self.winner_rows(gaps, prices, price_free=price_free)
            if pair_budget:
                extra, budgets = pair_winner_rows(self, gaps, lo, hi, prices,
                                                  price_free=price_free, unshifted=True)
                rows.extend(extra)
                limits.extend(budgets)
            return rows, limits

        rows, limits = constraints((np.full(3, PRICE_LOW), np.full(3, PRICE_HIGH)))
        result = self.lp(base, rhs, domains, rows, limits)
        if result.status == 2:
            return "base", 0., 1
        if not result.success:
            return "unresolved", 0., 1
        if result.fun > EPS:
            return "winner", float(result.fun), 1
        if price_splits < 2 or not gaps:
            return "survives", float(result.fun), 1

        candidates = np.linspace(PRICE_LOW, PRICE_HIGH, price_splits+1)
        solves = 1
        minimum = np.inf
        uncertain = False
        for i in range(price_splits):
            for j in range(price_splits):
                l0, u0 = candidates[i:i+2]
                l1, u1 = candidates[j:j+2]
                l2, u2 = max(PRICE_LOW, -u0-u1), min(PRICE_HIGH, -l0-l1)
                if l2>u2:
                    continue
                prices = np.array([l0, l1, l2]), np.array([u0, u1, u2])
                rows, limits = constraints(prices, price_free=False)
                result = self.lp(base, rhs, domains, rows, limits)
                solves += 1
                if not result.success:
                    uncertain = True
                    continue
                if result.fun <= EPS:
                    return "survives", float(result.fun), solves
                minimum = min(minimum, result.fun)
        if uncertain or not np.isfinite(minimum):
            return "unresolved", 0., solves
        return "priced-winner", float(minimum), solves


def run_box(args):
    return MODEL.test(*args)


def read_inputs(path):
    data = path.read_bytes()
    receipt = json.loads(data)
    if (receipt["correlation"] != "3/4" or not receipt["settings"].get("d3")
            or receipt["settings"].get("regret_coordinates")):
        raise ValueError("Expected the expanded three-quarter D3 representative receipt")
    coord = np.array([[float(arb(t).mid()) for t in pair]
                      for pair in receipt["coordinate_bounds"]])
    frontier = np.array([[[float(Fraction(t)) for t in bounds] for bounds in row["box"]]
                         for row in receipt["frontier"]])
    return receipt, sha256(data).hexdigest(), coord, frontier


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", required=True, type=Path)
    parser.add_argument("--radial", type=int, default=12)
    parser.add_argument("--angular", type=int, default=12)
    parser.add_argument("--cutoff", type=int, default=8)
    parser.add_argument("--degree", type=int, default=12)
    parser.add_argument("--spectral-tangents", type=int, default=9,
                        help="samples for degreewise reference-weight tangents, 0 disables")
    parser.add_argument("--spectral-links", action=argparse.BooleanOptionalAction, default=True,
                        help="link the two spectra at low degrees, at r^2 and in slope")
    parser.add_argument("--mode", choices=("mean", "range"), default="mean")
    parser.add_argument("--winner", choices=("baseline", "unshifted", "shifted"), default="shifted")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--price-splits", type=int, default=1)
    parser.add_argument("--pair-budget", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--probe", type=Path,
                        help="rerun base and unresolved cases plus the 24 closest surviving margins")
    parser.add_argument("--output", type=Path, help="write numerical scores and ranked survivor paths")
    args = parser.parse_args()
    if min(args.radial, args.angular, args.cutoff, args.workers, args.price_splits) < 1:
        parser.error("grid sizes and worker count must be positive")
    if args.spectral_tangents < 0:
        parser.error("--spectral-tangents must be nonnegative")
    if args.degree < 3 or args.limit is not None and args.limit < 1:
        parser.error("use degree at least 3 and a positive optional limit")
    receipt, digest, caps, frontier = read_inputs(args.resume)
    count = len(frontier)
    entries = receipt["frontier"]
    if args.probe:
        prior = json.loads(args.probe.read_text())
        if prior["summary"]["resume_sha256"] != digest:
            parser.error("--probe uses a different frontier input")
        ranked = prior["rankings"]
        nearby = [row for row in ranked if row["numerical_result"] == "survives"][:24]
        incomplete = [row for row in ranked if row["numerical_result"] in ("base", "unresolved")]
        indices = {tuple(map(tuple, entry["path"])): j for j, entry in enumerate(entries)}
        selected = [indices[tuple(map(tuple, row["path"]))] for row in incomplete+nearby]
        frontier = frontier[selected]
        entries = [entries[j] for j in selected]
    frontier, entries = frontier[:args.limit], entries[:args.limit]
    global MODEL
    MODEL = Model(args.radial, args.angular, args.cutoff, args.degree, args.mode,
                  spectral_tangents=args.spectral_tangents, spectral_links=args.spectral_links)
    if not len(frontier):
        parser.error("The numerical search requires a nonempty frontier")
    intervals = np.array([MODEL.head(box, caps) for box in frontier])
    valid = np.all(intervals[:, 0] <= intervals[:, 1], axis=(1, 2))
    margins = (transport_margins(intervals[valid, 0], intervals[valid, 1],
                                 rho=RHO, scaled_slope=MODEL.slope)
               if valid.any() else {})
    transport = np.zeros(len(frontier), dtype=bool)
    for values in margins.values():
        transport[valid] |= values > EPS
    tasks = [(box, caps, args.winner, args.price_splits, args.pair_budget)
             for i, box in enumerate(frontier) if not transport[i]]
    if args.workers == 1:
        tested = list(map(run_box, tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            tested = list(pool.map(run_box, tasks, chunksize=16))
    lp_results = iter(tested)
    results = [("transport", 0., 0) if skipped else next(lp_results) for skipped in transport]
    solved = [r[1] for r in results if r[0] in ("survives", "winner", "priced-winner")]
    summary = {
        "scope": "floating-point screening only",
        "total": count, "tested": len(results), "counts": dict(Counter(r[0] for r in results)),
        "solves": sum(r[2] for r in results),
        "winner_margin_range": [min(solved), max(solved)] if solved else None,
        "transport_max": {name: float(max(values)) for name, values in margins.items()},
        "resume_sha256": digest, "mode": args.mode, "grid": [args.radial, args.angular, args.cutoff],
        "degree": args.degree, "price_splits": args.price_splits, "winner": args.winner,
        "pair_budget": args.pair_budget, "probe": args.probe is not None,
        "spectral_tangents": args.spectral_tangents, "spectral_links": args.spectral_links,
    }
    if args.output:
        rankings = [{"path": entry["path"], "numerical_result": status, "margin": margin}
                    for entry, (status, margin, _) in zip(entries, results, strict=True)]
        rankings.sort(key=lambda row: row["margin"], reverse=True)
        args.output.write_text(json.dumps({"summary": summary, "rankings": rankings})+"\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
