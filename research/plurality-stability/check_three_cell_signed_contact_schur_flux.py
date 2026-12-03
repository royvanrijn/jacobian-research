"""Replay the lower-gap shared-head exclusions using the interface Schur bounds."""

import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

from flint import arb
import numpy as np

import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_directional_head as directions
import check_three_cell_signed_contact_lower_gap_frontier as lower
import three_cell_signed_contact_shared_head as shared
from check_three_cell_signed_contact_band import simplex_values
from check_three_cell_signed_contact_coupled import (
    ConicRows, UNIT, arbq, constant, dot, dual_affine,
)

RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_schur_flux_verification.json.xz"
)


@lru_cache(maxsize=1)
def flux_constants():
    left, right = lower.BAND
    iso_perimeter_squared = (-2*(arb(1)/3).erfinv()**2).exp()/(2*arb.pi())
    _, simplex_slope, _ = simplex_values(right)
    # The scaled slope r S'_r(T) increases by Hermite positivity.
    edge_coeff = iso_perimeter_squared/(arbq(right)*simplex_slope)
    isotropic = 3*edge_coeff/2
    # r^2(1-r) takes its minimum at an endpoint on this band.
    cubic = arbq(min(left**2*(1-left), right**2*(1-right)))
    ambient = ((1/isotropic-arbq(left))/cubic).upper()
    rank_one = ((1/(2*edge_coeff)-arbq(left))/cubic).upper()
    return ambient, rank_one


def flux_rows(problem, lift, head, bounds):
    """Bound Q = C^-T (sum B_i^2) C^-1 on fixed probes throughout the box."""
    center = tuple((lo+hi)/2 for lo, hi in bounds[:3])
    a, b, d = center
    determinant = a*d-b*b
    if determinant <= 0 or a <= 0:
        return
    inverse = np.array([[d,-b], [-b,a]], dtype=object)/determinant
    radii = [hi-c for (_, hi), c in zip(bounds[:3], center, strict=True)]
    perturbations = [
        np.array([[a,b], [b,d]], dtype=object) @ inverse
        for a,b,d in product(*[(-r,r) for r in radii])
    ]
    perturbations = [
        np.array([[arbq(t) for t in row] for row in matrix], dtype=object)
        for matrix in perturbations
    ]
    ambient, rank_one = flux_constants()
    sqrt_two = arb(2).sqrt()
    inverse = np.array([
        [arbq(t)*(arb(2)/3).sqrt() for t in row] for row in inverse
    ], dtype=object)
    half = arb(1)/2
    median = arb(3).sqrt()/2
    unit = 1/sqrt_two
    probes = (
        (((median,-half),), rank_one),
        (((median,half),), rank_one),
        (((arb(0),arb(1)),), rank_one),
        (((unit,arb(0)), (arb(0),unit)), ambient),
    )
    second = (
        head[3:6], head[6:9],
        [-a-b for a,b in zip(head[3:6],head[6:9],strict=True)],
    )
    for columns, bound in probes:
        probe = np.array(columns, dtype=object).T
        # The Frobenius norm is convex in the centroid error.
        error = max(sum(t*t for t in (p @ probe).ravel()).upper()
                    for p in perturbations).sqrt()
        upper = (bound.sqrt()+ambient.sqrt()*error)**2
        features = []
        for v,w in (inverse @ probe).T:
            for a,b,d in second:
                features.extend((a*(v*sqrt_two)+b*w, b*v+d*(w*sqrt_two)))
        problem.positive(constant(upper.upper())-sum(
            lift.product(t,t) for t in features
        ))


def model(box):
    retained = centroid.exact.contract(box)
    if retained is None:
        raise ValueError("An empty head needs no Schur certificate")
    rows, bounds = centroid.rows_and_box(*retained)
    if not all(-1 <= lo <= hi <= 1 for lo, hi in bounds):
        raise ValueError("Head and weight ranges must lie in [-1,1]")
    problem = ConicRows()
    coordinates = problem.new(len(bounds))
    for (lo, hi), value in zip(bounds, coordinates, strict=True):
        problem.positive(value-constant(lo), constant(hi)-value)
    for coefficients, rhs in rows:
        problem.positive(constant(rhs)-dot(coefficients, coordinates))
    problem.positive(dot(centroid.objective(),coordinates)-
                     constant(centroid.subtree.LOWER))

    framing = tuple((lo,hi) if lo<hi else (lo-1,hi+1) for lo,hi in bounds[:9])
    lift = shared.HeadLift(problem, coordinates[:9], framing)
    lift.coordinate_products()
    a,b,d = coordinates[:3]
    problem.soc(a+d, a-d, b*2)
    problem.positive(lift.product(a,d)-lift.product(b,b))
    problem.eq((lift.product(a,a)+lift.product(d,d))*Fraction(3,2)
               +lift.product(b,b)*3-coordinates[12])
    for j in range(3):
        q1,q2,z = coordinates[3+j], coordinates[6+j], coordinates[9+j]
        problem.eq((lift.product(q1,q1)+lift.product(q1,q2)
                    +lift.product(q2,q2))*2-z)
    flux_rows(problem, lift, coordinates, bounds)
    return problem, lift, bounds


def verify(box, witness):
    problem, lift, bounds = model(box)
    directions.add_directions(lift, witness["directions"])
    cap, defects = dual_affine(problem,witness["ray"])
    for defect, (lo, hi) in zip(defects,bounds):
        cap += max((defect*arbq(lo)).upper(),(defect*arbq(hi)).upper())
    # For every realized head each normalized lift entry is a product in [-1,1].
    cap += sum(abs(defect).upper() for defect in defects[len(bounds):])
    cap = (cap/UNIT).upper()
    if not cap < 0:
        raise ValueError("The exact conic ray does not separate")
    return cap


def validate(record):
    if (tuple(map(Fraction,record["interval"])) != lower.BAND or
            record["source_sha256"] != centroid.exact.digest(lower.RECEIPT)):
        raise ValueError("The Schur receipt must use the pinned lower-gap source")
    source = centroid.load(lower.RECEIPT)
    _, root = lower.setup(source)
    open_boxes = {path:box for path,box in root.items()
                  if path not in source["overlays"]}
    witnesses = record["witnesses"]
    if not isinstance(witnesses,dict) or not witnesses or not witnesses.keys() <= open_boxes.keys():
        raise ValueError("Each witness must exclude an entire open representative")
    margins = [verify(open_boxes[path],witness) for path,witness in witnesses.items()]
    return {
        "interval": record["interval"],
        "previously_open": len(open_boxes),
        "closed_representatives": len(witnesses),
        "open_representatives": len(open_boxes)-len(witnesses),
        "largest_dual_upper": str(max(margins)),
    }


def combine_subintervals(schur_record, schur_summary, workers):
    import check_three_cell_signed_contact_lower_gap_refinement as refinement

    record = centroid.load(refinement.RECEIPT)
    refinement.validate(record, workers)
    schur_paths = set(schur_record["witnesses"])
    return [
        {
            "interval": [str(lower.BAND[0]), band["interval"][1]],
            "remaining_representatives": (
                schur_summary["previously_open"] - len(schur_paths | band["trees"].keys())
            ),
        }
        for band in record["bands"]
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--with-subintervals", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    record = centroid.load(args.verify)
    summary = validate(record)
    if args.with_subintervals:
        summary["subintervals"] = combine_subintervals(record, summary, args.workers)
    print(summary)


if __name__ == "__main__":
    main()
