"""Numerical comparison of shared quadratic Hermite head relaxations."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx
import numpy as np
from scipy import sparse

import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_coupled import Affine, PAIRS, arbq, constant, dot
from check_three_cell_signed_contact_projection import DIRECTIONS
from three_cell_signed_contact_geometry import (
    _SUPPORT_BITS, _centroid_bank, _projected_variance_floors, _quadratic_bounds,
)
import three_cell_signed_contact_winner_transport as transport


ORIGINAL_LEAVES = (
    transport.SURVIVOR,
    "01112101102051317001102101102100",
    "01112101102051317001102101102101102000",
)
MODELS = ("base", "rlt", "psd", "geometry_base", "geometry", "all")


def assemble(box, rate):
    """Reuse the paired signed cone and obtain its degree-one and degree-two weights."""
    pair_weights = []
    pair_rows = transport.pair_rows

    def capture_pairs(problem, *args):
        offset = problem.variables
        result = pair_rows(problem, *args)
        pair_weights.extend(tuple(Affine({offset + j*(transport.DEGREE+1) + i: arb(1)})
                                  for i in range(2)) for j in range(len(PAIRS)))
        return result

    with patch.object(transport, "pair_rows", capture_pairs):
        problem, _, head, _, coordinates, *_ = transport.transported_model(box, SETUP, rate)
    return problem, head, coordinates, pair_weights


class HeadLift:
    """Use one second-moment matrix of coordinates rescaled to [-1,1]."""

    def __init__(self, problem, coordinates, box):
        self.problem = problem
        self.n = len(coordinates)
        self.indices = {next(iter(x.coefficients)): i for i, x in enumerate(coordinates)}
        self.centers = [(lo+hi)/2 for lo, hi in box]
        self.radii = [(hi-lo)/2 for lo, hi in box]
        self.y = [(x-constant(c))*(1/d) for x, c, d in
                  zip(coordinates, self.centers, self.radii, strict=True)]
        entries = iter(problem.new(self.n*(self.n+1)//2))
        self.gram = [[None]*self.n for _ in range(self.n)]
        for i, j in combinations_with_replacement(range(self.n), 2):
            self.gram[i][j] = self.gram[j][i] = next(entries)

    def psd_rows(self):
        matrix = [[constant(1), *self.y],
                  *[[y, *row] for y, row in zip(self.y, self.gram, strict=True)]]
        sqrt_two = arb(2).sqrt()
        return [matrix[i][j]*(sqrt_two if i != j else 1)
                for j in range(self.n + 1) for i in range(j+1)]

    def normal_form(self, expression):
        offset = expression.coefficients.get(-1, arb(0))
        coefficients = [arb(0) for _ in range(self.n)]
        for index, value in expression.coefficients.items():
            if index >= 0:
                i = self.indices[index]
                offset += value*arbq(self.centers[i])
                coefficients[i] = value*arbq(self.radii[i])
        return offset, coefficients

    def product(self, left, right):
        l0, a = self.normal_form(left)
        r0, b = self.normal_form(right)
        out = constant(l0*r0)
        for i, (ai, bi) in enumerate(zip(a, b, strict=True)):
            out += self.y[i]*(ai*r0+l0*bi)
            for j in range(i, self.n):
                aj, bj = a[j], b[j]
                c = ai*bj if i == j else ai*bj+bi*aj
                if not c.is_zero():
                    out += self.gram[i][j]*c
        return out

    def coordinate_products(self):
        one = constant(1)
        for i, j in combinations_with_replacement(range(self.n), 2):
            x, y = self.y[i], self.y[j]
            xy = self.gram[i][j]
            self.problem.positive(one+x+y+xy, one+x-y-xy, one-x+y-xy, one-x-y+xy)

    def bound_products(self, expression):
        offset, coefficients = self.normal_form(expression)
        for i in range(self.n):
            product_row = self.y[i]*offset + dot(coefficients, self.gram[i])
            self.problem.positive(expression-product_row, expression+product_row)

    def spectral_rows(self, head, pair_weights):
        target = np.array(signed.simplex_moments(), dtype=object)
        for k, cols in enumerate((slice(0, 2), slice(2, 5))):
            terms = head[:, cols].ravel()
            trans = [x-constant(t) for x, t in zip(terms, target[:, cols].ravel(), strict=True)]
            signed_weight = Affine({self.problem.signed_spectrum[k]: arb(1)})
            self.problem.eq(
                sum(self.product(x, x) for x in terms)-self.problem.absolute_spectrum[k],
                sum(self.product(x, x) for x in trans)-signed_weight,
            )
            for pairing, (i, j) in enumerate(PAIRS):
                self.problem.eq(sum(self.product(x, x) for x in head[i, cols]-head[j, cols])
                                -pair_weights[pairing][k])


def geometry(problem, head, coordinates, lift, include_products):
    a, b, d = coordinates[:3]
    sqrt_three, sqrt_two = arb(3).sqrt(), arb(2).sqrt()
    problem.soc(a+d, a-d, b*2)
    affine_bounds = [a-d, b, (a-d)*sqrt_three-b*2]
    problem.positive(*affine_bounds)
    for x, y, z, c in _centroid_bank():
        cut = constant(Fraction(c, 2**_SUPPORT_BITS))-a*x-b*y-d*z
        affine_bounds.append(cut)
        problem.positive(cut)
    for row in head:
        for j, (lo, hi) in enumerate(_quadratic_bounds(), 2):
            low, high = row[j]-constant(lo), constant(hi)-row[j]
            affine_bounds.extend((low, high))
            problem.positive(low, high)

    p = arb(1)/3
    label_floor, complement_floor = _projected_variance_floors()
    if lift is None:
        for x, y, xx, xy, yy in head:
            for u, v in DIRECTIONS:
                scale = arb(u*u+v*v)
                mean = (x*u+y*v)*(1/scale.sqrt())
                second = (xx*(u*u*sqrt_two)+xy*(2*u*v)+yy*(v*v*sqrt_two))*(1/scale)
                problem.energy([mean], second+constant(p-label_floor), constant(Fraction(1, 3)))
                problem.energy([mean], -second+constant(2*p-complement_floor), constant(Fraction(2, 3)))
        return

    problem.positive(lift.product(a, d)-lift.product(b, b))
    if include_products:
        for bound in affine_bounds:
            lift.bound_products(bound)

    for x, y, xx, xy, yy in head:
        qx, qy, qxy = lift.product(x, x), lift.product(y, y), lift.product(x, y)
        for sign, scale, floor in ((1, 3, p-label_floor), (-1, Fraction(3, 2), 2*p-complement_floor)):
            off = xy*sign-qxy*scale
            left = constant(floor)+xx*(sign*sqrt_two)-qx*scale
            right = constant(floor)+yy*(sign*sqrt_two)-qy*scale
            problem.soc(left+right, left-right, off*2)
    for row in head:
        problem.positive(constant(Fraction(2, 9))-sum(lift.product(t, t) for t in row))
    radial = [(row[2]+row[4])*(1/sqrt_two) for row in head]
    problem.positive(constant(Fraction(11, 50))-sum(lift.product(t, t) for t in radial))


def solve(problem, coordinates, psd_rows):
    import clarabel

    rows = [*problem.rows(), *psd_rows]
    row_ids, col_ids, entries = [], [], []
    offsets = np.zeros(len(rows))
    for k, row in enumerate(rows):
        for j, coefficient in row.coefficients.items():
            value = float(coefficient.mid())
            if j < 0:
                offsets[k] = value
            else:
                row_ids.append(k)
                col_ids.append(j)
                entries.append(-value)
    p = problem.variables
    matrix = sparse.csc_matrix((entries, (row_ids, col_ids)), shape=(len(rows), p))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    if psd_rows:
        cones.append(clarabel.PSDTriangleConeT(len(coordinates)+1))
    settings = clarabel.DefaultSettings()
    settings.verbose, settings.max_threads, settings.time_limit = False, 1, 35.
    settings.max_iter = 250
    result = clarabel.DefaultSolver(sparse.csc_matrix((p, p)), np.zeros(p), matrix, offsets,
                                    cones, settings).solve()
    case = dict(status=str(result.status), residuals=[result.r_prim, result.r_dual])
    if case["status"] in transport.FEASIBLE:
        x = np.array([result.x[next(iter(y.coefficients))] for y in coordinates])
        head = (COORDINATES @ x).reshape(3, 5)
        actual = np.array([np.sum(head[:, :2]**2), np.sum(head[:, 2:]**2)])
        represented = np.array([result.x[j] for j in problem.spectrum_indices[:2]])
        case.update(coordinates=x.tolist(), represented=represented.tolist(),
                    actual=actual.tolist(), inflation=(represented-actual).tolist())
    return case


def trial(spec):
    path, rate, variant = spec
    box = signed.path_box(path) if path != "simplex" else transport.simplex_box(COORDINATES)
    try:
        problem, head, coordinates, pair_weights = assemble(box, rate)
    except ValueError as exc:
        if str(exc) != "Empty retained head interval":
            raise
        return dict(path=path, rate=str(rate), variant=variant, status="EmptyHeadInterval")

    psd_rows = []
    if variant in ("rlt", "psd", "geometry", "all"):
        lift = HeadLift(problem, coordinates, box)
        lift.coordinate_products()
        lift.spectral_rows(head, pair_weights)
        if variant != "rlt":
            psd_rows = lift.psd_rows()
        if variant in ("geometry", "all"):
            geometry(problem, head, coordinates, lift, include_products=variant == "all")
    elif variant == "geometry_base":
        geometry(problem, head, coordinates, None, include_products=False)

    case = solve(problem, coordinates, psd_rows)
    case.update(path=path, rate=str(rate), variant=variant)
    return case


def full_branch(path, rate, depth):
    if depth == 0:
        return [path]
    d = [(hi-lo)/2 for lo, hi in signed.path_box(path)]
    # Decrease in the affine secant error for 2*r*W1 + r**2*W2.
    gains = [Fraction(9, 4)*rate*scale*s*s for s, scale in zip(d[:3], (1, 2, 1), strict=True)]
    for j in range(3, 9):
        other = j+3 if j < 6 else j-3
        gains.append(rate**2*(Fraction(3, 2)*d[j]**2+d[j]*d[other]))
    split = max(range(9), key=gains.__getitem__)
    return [child for side in range(2) for child in full_branch(path+str(split)+str(side),
                                                               rate, depth-1)]


def main():
    import clarabel

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = signed.PRECISION

    global SETUP, COORDINATES
    archive = signed.read_record(signed.RECEIPT)
    caps, grid, _, whiten, local, reference = signed.prepare(archive, args.workers)
    SETUP = grid, whiten, local, reference, caps
    COORDINATES = transport.coordinates_matrix()

    specs = list(product((*ORIGINAL_LEAVES, "simplex"), (transport.RHO,), MODELS))
    matched = ("geometry_base", "all")
    specs.extend(product(full_branch(transport.SURVIVOR, transport.RHO, 4), (transport.RHO,), matched))
    specs.extend(product((transport.SURVIVOR,), transport.BAND, matched))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        cases = list(pool.map(trial, specs))
    receipt = dict(assurance="floating-point midpoint screening", clarabel=clarabel.__version__,
                   head_branch_depth=4, cases=cases)
    args.output.write_text(json.dumps(receipt, indent=2)+"\n")


if __name__ == "__main__":
    main()
