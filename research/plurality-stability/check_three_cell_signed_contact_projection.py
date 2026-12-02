"""Replay projected Gaussian moment exclusions on the factored contact frontier."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path

from flint import arb, ctx
import numpy as np

from check_three_cell_signed_contact_centroid import (
    HERE, PARENT, conditional_geometry, conditional_items, materialize, parent_path,
    verify as verify_geometry,
)
from check_three_cell_signed_contact_global import (
    PRECISION, centroid_entries, endpoints, moments, number, replay,
)
from three_cell_signed_contact_envelope import quadratic_envelope_bound
from three_cell_signed_contact_projection import (
    projected_mean_bounds, projected_moment_reason, projected_propagation_bounds,
    projected_propagation_reason, projected_second_moment_box, projected_second_moment_ranges,
)


GEOMETRY = HERE / "three_cell_signed_contact_geometric_verification.json"
DIRECTIONS = ((1, 0), (0, 1), (2, 1), (1, 1), (1, 2), (-1, 2), (-1, 1), (-2, 1))
REALIZER_PARENT = ((0, 1), (1, 1), (2, 1), (0, 1), (1, 0), (2, 0), (5, 0), (3, 1), (7, 0))
REALIZER_LOCAL = "10000110100"


def verify_realizer(box):
    """Check strict box membership of a balanced inside/outside fan."""
    from three_cell_signed_contact_assignment import simplex_moments

    simplex = simplex_moments()
    kappa = simplex[0][0]
    r = number(Fraction(3, 4))
    tail = (-r*r/2).exp()
    alpha = (r/arb(2).sqrt()).erf() - r*tail*(2/arb.pi()).sqrt()
    beta = 1 - tail*(1+r*r/2)
    c, s = number(Fraction(40, 41)), number(Fraction(9, 41))
    a, b, d = kappa*(1-alpha+alpha*c), kappa*alpha*s, kappa*(1-alpha-alpha*c)
    if not (a > d and b > 0 and 2*b < arb(3).sqrt()*(a-d)):
        raise ValueError("The realizer is outside the interior of the D3 wedge")
    if not 3*kappa*(2*kappa-a-d)/2 > number(Fraction(1, 6_400_000_000)):
        raise ValueError("The realizer does not separate from the local regret cutoff")
    root = arb(2).sqrt()
    values = [a, b, d]
    for _, _, xx, xy, yy in simplex[:2]:
        hx, hy = root*xx, root*yy
        reflected_xx = c*c*hx + 2*c*s*xy + s*s*hy
        reflected_xy = c*s*(hx-hy) + (s*s-c*c)*xy
        reflected_yy = s*s*hx - 2*c*s*xy + c*c*hy
        values.extend(((1-beta)*xx + beta*reflected_xx/root,
                       (1-beta)*xy + beta*reflected_xy,
                       (1-beta)*yy + beta*reflected_yy/root))
    if not all(number(lo) < x < number(hi) for x, (lo, hi) in zip(values, box, strict=True)):
        raise ValueError("The realizer is outside the interior of its projected box")


def outside_wedge(box):
    a_max, b_min, b_max, d_min = box[0][1], *box[1], box[2][0]
    width = a_max - d_min
    return width < 0 or b_max < 0 or (b_min > 0 and 4*b_min*b_min > 3*width*width)


def unresolved(parent, geometric):
    """Yield the surviving products with stable bit indices in each parent."""
    skipped = {parent_path(x["path"]): x for x in geometric["conditional_prunes"]}
    for path, (box, projected) in conditional_geometry(
            parent, geometric["groups"], geometric["direct_prunes"]).items():
        removed = (dict(conditional_items(skipped[path], projected)) if path in skipped else {})
        yield path, projected, [(i, local, child + box[3:])
                                for i, (local, child) in enumerate(projected.items())
                                if local not in removed]


@lru_cache(maxsize=16384)
def mean_bounds(box):
    a, b, d = centroid_entries(box)
    s = arb(3).sqrt()
    return projected_mean_bounds(
        ((a, b), ((-a+s*b)/2, (-b+s*d)/2), ((-a-s*b)/2, (-b-s*d)/2)))


@lru_cache(maxsize=2048)
def second_ranges(box):
    head = moments(((0, 0),)*3 + box)
    return projected_second_moment_ranges(head), projected_second_moment_box(head)


@lru_cache(maxsize=16384)
def propagated_bounds(box):
    return projected_propagation_bounds(mean_bounds(box))


def sharp_reason(box):
    bound = mean_bounds(box[:3])
    if bound is None:
        return "projected-centroid-cap"
    ranges, matrix_box = second_ranges(box[3:])
    return (projected_moment_reason(None, mean_bounds=bound, second_ranges=ranges)
            or projected_propagation_reason(propagated_bounds(box[:3]), matrix_box))


@lru_cache(maxsize=16384)
def joint_cut(direction, scores):
    """Return exact directed affine coefficient intervals and an upper bound."""
    u, v = direction
    norm = number(u*u+v*v)
    scale = norm.sqrt()
    s, t = arb(3).sqrt(), arb(2).sqrt()
    l0, l1 = (scores[i][0] - scores[2][0] for i in range(2))
    m0, m1 = (scores[i][1] - scores[2][1] for i in range(2))
    first = number(m0 - m1/2)
    second = s * number(m1/2)
    q = (t*u*u/norm, 2*u*v/norm, t*v*v/norm)
    coeff = ((u*first)/scale, (v*first+u*second)/scale, (v*second)/scale,
             *(x*number(l0) for x in q), *(x*number(l1) for x in q))
    constant = sum((lam+beta for lam, _, beta in scores), Fraction(0))/3
    rhs = quadratic_envelope_bound(scores) - number(constant)
    if not rhs.is_finite():
        raise ValueError("Nonfinite support enclosure")
    return tuple(map(endpoints, coeff)), endpoints(rhs)[1]


def joint_excludes(box, bound):
    coefficients, rhs = bound
    return sum((min(cl*xl, cl*xu, cu*xl, cu*xu)
                for (cl, cu), (xl, xu) in zip(coefficients, box)), Fraction(0)) > rhs


def price_directions(order):
    """Use a finite Gaussian grid only to propose rational balance prices."""
    from scipy.optimize import minimize
    from scipy.special import ndtr

    breaks = np.linspace(-9, 9, 721)
    pdf = np.exp(-breaks**2/2)/np.sqrt(2*np.pi)
    cdf = ndtr(breaks)
    # Symmetric integration on cells, using the exact form of the three cell moments.
    mass = np.diff(cdf)
    first = pdf[:-1]-pdf[1:]
    second = mass+breaks[:-1]*pdf[:-1]-breaks[1:]*pdf[1:]
    for l0, m0, l1, m1 in product(range(-order, order+1), repeat=4):
        if gcd(l0, m0, l1, m1) != 1 or (not l0 and not l1):
            continue
        forms = np.stack((l0*second+m0*first, l1*second+m1*first,
                          np.zeros_like(mass)), axis=1)

        def objective(prices):
            scores = forms.copy()
            scores[:, :2] += mass[:, None]*prices
            winners = scores.argmax(axis=1)
            winner_mass = np.bincount(winners, weights=mass, minlength=3)
            return scores.max(axis=1).sum() - prices.sum()/3, winner_mass[:2]-1/3

        result = minimize(objective, np.zeros(2), jac=True, method="BFGS",
                          options={"gtol": .002, "maxiter": 60})
        b0, b1 = (Fraction(round(float(b)*1024), 1024) for b in result.x)
        yield ((Fraction(l0), Fraction(m0), b0),
               (Fraction(l1), Fraction(m1), b1),
               (Fraction(0), Fraction(0), Fraction(0)))


def proposals(boxes, bounds):
    """Use floating arithmetic only to prioritize directed comparison."""
    if not boxes or not bounds:
        return
    lo = np.array([[float(x[0]) for x in box] for box in boxes])
    hi = np.array([[float(x[1]) for x in box] for box in boxes])
    mids = np.array([[float((a+b)/2) for a, b in coeff] for coeff, _ in bounds])
    above = np.maximum(mids, 0).T.copy()
    below = np.minimum(mids, 0).T.copy()
    rhs = np.array([float(r) for _, r in bounds])
    for start in range(0, len(boxes), 512):
        sl = slice(start, start+512)
        violations = lo[sl] @ above + hi[sl] @ below - rhs
        for offset, row in enumerate(violations):
            i = int(row.argmax())
            if row[i] > 0 and joint_excludes(boxes[start+offset], bounds[i]):
                yield start+offset, i


def serialize_proof(proof):
    direction, scores = proof
    return [list(direction), [[str(x) for x in row] for row in scores]]


def deserialize_proof(proof):
    direction, rows = proof
    direction = tuple(direction)
    if direction not in DIRECTIONS or any(type(x) is not int for x in direction):
        raise ValueError("Invalid projection direction")
    if len(rows) != 3 or any(len(row) != 3 for row in rows):
        raise ValueError("Invalid quadratic scores")
    return direction, tuple(tuple(Fraction(x) for x in row) for row in rows)


def mask_rows(prunes):
    for path, masks in prunes.items():
        yield {"path": path, "masks": {name: format(bits, "x") for name, bits in masks.items()}}


def generate(parent, geometric, order):
    candidates = [(direction, scores) for scores in price_directions(order) for direction in DIRECTIONS]
    bounds = [joint_cut(*candidate) for candidate in candidates]
    used_candidates, proofs = {}, []
    prunes = {}
    pending = []

    for path, _, survivors in unresolved(parent, geometric):
        for i, local, box in survivors:
            reason = sharp_reason(box)
            if reason is not None:
                masks = prunes.setdefault(path, {})
                name = "propagation" if reason == "projected-square-propagation" else "sharp"
                masks[name] = masks.get(name, 0) | 1 << i
            else:
                pending.append((path, i, local, box))

    for j, candidate in proposals([row[3] for row in pending], bounds):
        if candidate not in used_candidates:
            used_candidates[candidate] = str(len(proofs))
            proofs.append(serialize_proof(candidates[candidate]))
        path, i, _, _ = pending[j]
        name = used_candidates[candidate]
        masks = prunes.setdefault(path, {})
        masks[name] = masks.get(name, 0) | 1 << i

    return {"proofs": proofs, "prunes": list(mask_rows(prunes)), "slope_order": order}


def check_and_measure(parent, geometric, record):
    proofs = tuple(map(deserialize_proof, record["proofs"]))
    if len(set(proofs)) != len(proofs):
        raise ValueError("Repeated quadratic support proof")
    bounds = {str(i): joint_cut(*proof) for i, proof in enumerate(proofs)}
    rows = {}
    for item in record["prunes"]:
        path = parent_path(item["path"])
        if path in rows or not item["masks"]:
            raise ValueError("Duplicate or empty projected proof mask")
        rows[path] = item

    count, volume, wedge_count = Counter(), Counter(), 0
    kept, prunes = {}, {}
    for path, projected, survivors in unresolved(parent, geometric):
        row = rows.pop(path, None)
        pruned = dict(conditional_items(row, projected)) if row else {}
        for _, local, box in survivors:
            weight = Fraction(1, 2 ** (len(path) + len(local)))
            if local in pruned:
                proof = pruned.pop(local)
                if proof in ("sharp", "propagation"):
                    reason = sharp_reason(box)
                    valid = (reason is not None
                             and (reason == "projected-square-propagation") == (proof == "propagation"))
                    kind = proof
                else:
                    valid = proof in bounds and joint_excludes(box, bounds[proof])
                    kind = "joint"
                if not valid:
                    raise ValueError(f"Unproved projected exclusion at {path}, {local}")
                count[kind] += 1
                volume[kind] += weight
                prunes[path, local] = proof
            elif outside_wedge(box):
                wedge_count += 1
                volume["wedge"] += weight
            else:
                kept[path, local] = box
        if pruned:
            raise ValueError("Projected proof overlaps an earlier exclusion")
    if rows:
        raise ValueError("Projected proof has unknown parent")

    excluded = Fraction(geometric["summary"]["excluded_volume"]) + sum(
        volume[kind] for kind in ("sharp", "propagation", "joint"))
    wedge_open = 1-excluded-volume["wedge"]
    key = REALIZER_PARENT, REALIZER_LOCAL
    if key in kept:
        verify_realizer(kept[key])
    assert wedge_open == sum((Fraction(1, 2 ** (len(path) + len(local))) for path, local in kept), Fraction(0))
    summary = {"sharp_prunes": count["sharp"], "propagation_prunes": count["propagation"],
               "joint_prunes": count["joint"], "sharp_volume": str(volume["sharp"]),
               "propagation_volume": str(volume["propagation"]), "joint_volume": str(volume["joint"]),
               "excluded_volume": str(excluded), "frontier": wedge_count+len(kept),
               "wedge_discards": wedge_count, "wedge_frontier": len(kept),
               "wedge_open_volume": str(wedge_open), "geometric_realizer": key in kept}
    return summary, prunes


def resume_record(parent, geometry, projection, pruned, use_wedge):
    """Extend the checked geometric receipt with replayable proof leaves."""
    result = materialize(parent, geometry)
    frontier = []
    geometry_paths = {parent_path(entry["path"]): entry for entry in parent["frontier"]}
    proofs = projection["proofs"]
    for entry in result["frontier"]:
        full_path = parent_path(entry["path"])
        prefix = next((full_path[:i] for i in range(len(full_path)+1)
                       if full_path[:i] in geometry_paths), None)
        if prefix is None:
            raise ValueError("Missing adaptive parent for the projected leaf")
        local = "".join(str(side) for _, side in full_path[len(prefix):])
        proof = pruned.get((prefix, local))
        witness = None
        if proof in ("sharp", "propagation"):
            mode, reason = "projected-sharp", "projected-centroid-second-moment"
        elif proof is not None:
            mode, reason, witness = "projected-joint", "projected-quadratic-support", proofs[int(proof)]
        elif use_wedge and outside_wedge(tuple(tuple(map(Fraction, interval)) for interval in entry["box"])):
            mode, reason = "d3", "centroid-d3-wedge"
        else:
            frontier.append(entry)
            continue
        result["prunes"].append({"path": entry["path"], "reason": reason, "geometry": mode,
                                 "witness": witness})
    result["frontier"] = frontier
    result["status"] = "incomplete" if frontier else "excluded"
    result["settings"] = dict(result["settings"], d3=use_wedge)
    if use_wedge:
        result["scope"] += ", restricted to simultaneous D3 representatives"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, default=PARENT)
    parser.add_argument("--geometry", type=Path, default=GEOMETRY)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--materialize", type=Path)
    parser.add_argument("--d3", action="store_true", help="materialize the representative wedge")
    args = parser.parse_args()
    if args.order < 1:
        parser.error("--order must be positive")

    ctx.prec = PRECISION
    parent_data, geometry_data = args.parent.read_bytes(), args.geometry.read_bytes()
    parent, geometry = json.loads(parent_data), json.loads(geometry_data)
    replay(parent)
    verify_geometry(parent, parent_data, geometry)
    digest = sha256(geometry_data).hexdigest()
    if args.verify:
        record = json.loads(args.verify.read_bytes())
        if record["geometry_sha256"] != digest:
            raise ValueError("Projected receipt does not refer to this geometric input")
    else:
        record = generate(parent, geometry, args.order)
        record["geometry_sha256"] = digest
    summary, pruned = check_and_measure(parent, geometry, record)
    if args.verify and record["summary"] != summary:
        raise ValueError("Incorrect projected cover summary")
    record["summary"] = summary
    if args.output:
        args.output.write_text(json.dumps(record, separators=(",", ":")) + "\n")
    if args.materialize:
        full = resume_record(parent, geometry, record, pruned, args.d3)
        args.materialize.write_text(json.dumps(full, separators=(",", ":")) + "\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
