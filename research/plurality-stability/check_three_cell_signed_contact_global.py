"""Directed moment-box search for a planar three-cell right contact at r=3/4.

HiGHS proposes multipliers. Only a directed Arb bound or a necessary
condition removes a box. An unfinished search emits the full frontier.
"""

import argparse
from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from three_cell_signed_contact_assignment import AssignmentGrid
from three_cell_signed_contact_cuts import (
    LOCAL_REGRET_CUTOFF, contact_rows, in_certified_local_radius, stability_cut_reasons,
)
from three_cell_signed_contact_stationarity import transport_possible


RHO = Fraction(3, 4)
ANCHORS = (Fraction(1, 2), Fraction(1731, 2500))
WEIGHTS = (Fraction(1, 2),) * 2 + (Fraction(3, 16),) * 3
PRECISION = 96
PARAMETERS = ("b00", "b01", "b11", "q02", "q03", "q04", "q12", "q13", "q14")
ROOT = (
    (Fraction(0), Fraction(3, 8)),
    (Fraction(-1, 4), Fraction(1, 4)),
    (Fraction(0), Fraction(9, 20)),
) + ((Fraction(-1, 2), Fraction(1, 2)),) * 6
PRICE_BOUNDS = (Fraction(-3, 50), Fraction(1, 12))
DENOMINATOR = 2**20


def number(value):
    if isinstance(value, Fraction):
        return arb(value.numerator) / value.denominator
    return arb(value)


def interval(bounds):
    return number(bounds[0]).union(number(bounds[1]))


def exact_endpoint(value):
    mantissa, exponent = value.man_exp()
    return Fraction(int(mantissa)) * Fraction(2) ** int(exponent)


def endpoints(value):
    return exact_endpoint(value.lower()), exact_endpoint(value.upper())


def square(value):
    low, high = endpoints(value)
    small = 0 if low <= 0 <= high else min(low * low, high * high)
    return interval((small, max(low * low, high * high)))


def moments(box):
    """Absolute raw Hermite moments, with the Procrustes gauge imposed."""
    a, b, d, *q = map(interval, box)
    root_three = arb(3).sqrt()
    return [
        [a, b, *q[:3]],
        [(-a + root_three * b) / 2, (-b + root_three * d) / 2, *q[3:]],
        [(-a - root_three * b) / 2, (-b - root_three * d) / 2,
         *[-(left + right) for left, right in zip(q[:3], q[3:])]],
    ]


def simplex_numbers():
    r = number(RHO)
    pi = arb.pi()
    high = (-r).acos()
    low = (r / 2).acos()
    stability = arb(1) / 3 + 3 * (high**2 - low**2) / (4 * pi**2)
    slope = (3 * r / (2 * pi**2)
             * (high / (1 - r**2).sqrt() + low / (2 * (1 - r**2 / 4).sqrt())))
    return stability, slope


def sums_by_degree(rows):
    return [sum(square(x) for row in rows for x in row[start:stop])
            for start, stop in ((0, 2), (2, 5))]


def subtract(rows, reference):
    return [[x - t for x, t in zip(row, ref)] for row, ref in zip(rows, reference)]


def box_reason(box, head):
    trace_min = box[0][0] + box[2][0]
    if trace_min > Fraction(2, 3):
        with ctx.workprec(448):
            kappa = (arb(3) / (8 * arb.pi())).sqrt()
            regret = 9 / (8 * arb.pi()) - 3 * kappa * number(trace_min) / 2
            if in_certified_local_radius((0, max(0, endpoints(regret)[1]))):
                return "signed-local-radius"
    a, b, d = (interval(bounds) for bounds in box[:3])
    if a * d - square(b) < 0:
        return "gauge-psd"
    w1 = 3 * (square(a) + 2 * square(b) + square(d)) / 2
    if w1 < arb(2473) / 10000:
        return "contact-first-moment"
    if w1 > 9 / (8 * arb.pi()):
        return "first-moment-maximum"
    w2 = sums_by_degree(head)[1]
    if w1 + w2 > arb(2) / 3:
        return "parseval"
    if any(sum(square(x) for x in row) > arb(2) / 9 for row in head):
        return "label-parseval"
    radial = sum(square((row[2] + row[4]) / arb(2).sqrt()) for row in head)
    if radial > arb(11) / 50:
        return "radial-second-degree"
    reasons = stability_cut_reasons([endpoints(w1), endpoints(w2)],
                                    anchor_correlations=ANCHORS)
    if reasons:
        return reasons[0]
    if not transport_possible(head):
        return "hermite-transport"
    return None


@dataclass
class Inequality:
    coefficients: list[arb]
    bound: arb


def vector(length, entries):
    result = [arb(0) for _ in range(length)]
    for index, coefficient in entries.items():
        result[index] = number(coefficient)
    return result


def affine_objective(head, reference, length):
    """Use affine secants of the negative squared transfer coefficients."""
    coefficients = vector(length, {16: 2})
    constant = arb(0)
    for i, row in enumerate(subtract(head, reference)):
        for j, (difference, weight) in enumerate(zip(row, WEIGHTS)):
            lo, hi = map(number, endpoints(difference))
            scale = number(weight)
            coefficients[5 * i + j] = -scale * (lo + hi)
            constant += scale * ((lo + hi) * reference[i][j] + lo * hi)
    return coefficients, constant


def constraints(box, head, reference, length, min_mismatch):
    rows = []

    def add(entries, bound):
        rows.append(Inequality(vector(length, entries), number(bound)))

    root_three = arb(3).sqrt()
    layout = (
        {0: 1}, {1: 1}, {6: 1/root_three, 11: -1/root_three},
        {2: 1}, {3: 1}, {4: 1}, {7: 1}, {8: 1}, {9: 1},
    )
    for entries, (lo, hi) in zip(layout, box):
        add(entries, hi)
        add({i: -x for i, x in entries.items()}, -lo)
    rotation = {1: 1, 5: -1/root_three, 10: 1/root_three}
    add(rotation, 0)
    add({i: -x for i, x in rotation.items()}, 0)
    if min_mismatch:
        add({15: -1}, -min_mismatch)
    with ctx.workprec(448):
        kappa = (arb(3) / (8 * arb.pi())).sqrt()
        trace_cap = 2 * kappa - 2 * number(LOCAL_REGRET_CUTOFF) / (3 * kappa)
    add({0: 1, 6: 1/root_three, 11: -1/root_three}, trace_cap)
    w1, w2 = sums_by_degree(subtract(head, reference))
    weight_boxes = (w1, w2)
    positions = {"mismatch": 15, "score_loss": 17, "scaled_slope": 18}
    positions.update({("anchor_loss", anchor): 19+i for i, anchor in enumerate(ANCHORS)})
    # Every projected row is nonnegative. Maximize its omitted box-dependent
    # transfer weights separately in this row, then price the remaining terms.
    for cut in contact_rows(2, ANCHORS, last_chord=6):
        bound = number(cut.constant)
        entries = {}
        for key, coefficient in cut.coefficients.items():
            if key in positions:
                entries[positions[key]] = -coefficient
            else:
                degree = key[1]
                bound += (number(coefficient) * weight_boxes[degree-1]).upper()
        add(entries, bound)
    add({16: -1, 17: Fraction(1, 21)}, 0)
    return rows


def certify(grid, coeff, constant, rows, multipliers, prices, allowed):
    adjusted = list(coeff)
    for row, raw in zip(rows, multipliers, strict=True):
        if raw:
            scale = number(Fraction(raw, DENOMINATOR))
            constant -= scale * row.bound
            adjusted = [a + scale * b for a, b in zip(adjusted, row.coefficients)]
    price_vector = [number(Fraction(p, DENOMINATOR)) for p in prices]
    return constant + grid.dual_lower(adjusted, label_prices=price_vector, allowed=allowed)


def coordinate_bounds(grid, trial_prices=None):
    """Price five scalar moments with arbitrary exact trial quotas."""
    _, masses, features = grid.midpoint_arrays()
    bounds = []
    used_prices = []
    if trial_prices is not None and (len(trial_prices) != 10 or
                                     any(type(x) is not int for x in trial_prices)):
        raise ValueError("Invalid trial prices for the coordinate support")
    for j in range(5):
        sides = []
        for sign in (1, -1):
            values = sign * features[:, 0, j]
            order = np.argsort(values)
            index = np.searchsorted(np.cumsum(masses[order]), 1 / 3)
            guess = 0 if index >= len(order) else -values[order[index]]
            if not np.isfinite(guess):
                guess = 0
            raw = (round(guess * DENOMINATOR) if trial_prices is None
                   else trial_prices[len(used_prices)])
            used_prices.append(raw)
            price = number(Fraction(raw, DENOMINATOR))
            coefficient = vector(len(grid.feature_names), {j: sign})
            bound = grid.dual_lower(coefficient, label_prices=(price, arb(0), arb(0)))
            if not bound.is_finite():
                bound = -arb(1)
            sides.append(bound.lower())
        bounds.append((sides[0], -sides[1]))
    return bounds, used_prices


def restrict_head(head, bounds):
    restricted = []
    for row in head:
        clipped = []
        for value, (lower, upper) in zip(row, bounds, strict=True):
            lower = max(value.lower(), lower)
            upper = min(value.upper(), upper)
            if lower > upper:
                return None
            clipped.append(lower.union(upper))
        restricted.append(clipped)
    return restricted


def proposer_ranges(grid):
    return tuple(np.asarray([
        [[float(getattr(x, name)()) for x in row] for row in cell]
        for cell in grid.features
    ]) for name in ("lower", "upper"))


def propose(arrays, coeff, rows, masks, ranges=None):
    """Propose dyadic prices using averages or a conservative cell model."""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, hstack

    _, masses, features = arrays
    n_cells, _, size = features.shape
    matrix = np.asarray([[float(x.mid()) for x in row.coefficients] for row in rows])
    bounds = np.asarray([float(row.bound.upper()) for row in rows])
    objective = np.asarray([float(x.mid()) for x in coeff])
    allowed = np.asarray(masks)[:, None] & (1 << np.arange(3)) != 0
    ids, labels = np.where(allowed)
    table = features[ids, labels, :]
    index = np.arange(len(ids))
    lhs = csr_matrix((np.ones(len(ids)), (index, ids)), shape=(len(ids), n_cells))
    target = np.concatenate((-masses, bounds, np.full(3, 1 / 3)))
    domains = [(None, None)] * n_cells + [(0, 8)] * len(rows) + [(-8, 8)] * 3
    a_eq = b_eq = None
    if ranges is None:
        lhs = hstack([lhs, csr_matrix(-(table @ matrix.T)), csr_matrix(-np.eye(3)[labels])],
                     format="csr")
        rhs = table @ objective
    else:
        low, high = (values[ids, labels, :] for values in ranges)
        lhs = hstack([lhs, csr_matrix((len(ids), len(rows))), csr_matrix(-np.eye(3)[labels]),
                      csr_matrix(-low), csr_matrix(high)], format="csr")
        a_eq = hstack([csr_matrix((size, n_cells)), csr_matrix(-matrix.T),
                       csr_matrix((size, 3)), csr_matrix(np.eye(size)),
                       csr_matrix(-np.eye(size))], format="csr")
        b_eq = objective
        rhs = np.zeros(len(ids))
        domains += [(0, None)] * (2 * size)
        target = np.concatenate((target, np.full(2 * size, 1e-8)))
    result = linprog(target, A_ub=lhs, b_ub=rhs, A_eq=a_eq, b_eq=b_eq,
                     bounds=domains, method="highs")
    if result.x is None:
        return [0] * len(rows), [0, 0, 0]
    values = result.x[n_cells:n_cells+len(rows)+3]
    return ([max(0, round(v * DENOMINATOR)) for v in values[:-3]],
            [round(v * DENOMINATOR) for v in values[-3:]])


def choose_axis(box, depth):
    if depth < 6:
        return depth % 3
    return max(range(len(box)), key=lambda j: (box[j][1] - box[j][0])
               / (ROOT[j][1] - ROOT[j][0]))


def children(box, axis):
    lo, hi = box[axis]
    middle = (lo + hi) / 2
    return (box[:axis] + ((lo, middle),) + box[axis+1:],
            box[:axis] + ((middle, hi),) + box[axis+1:])


def encode(box):
    return [[str(a), str(b)] for a, b in box]


def winner_masks(grid, head):
    lows, highs = zip(*[list(zip(*map(endpoints, row))) for row in head])
    return grid.winner_mask(lows, highs, [PRICE_BOUNDS[0]] * 3, [PRICE_BOUNDS[1]] * 3)


def circular_exclusion(grid, masks):
    """Upper bound mixing and impurity from possible labels on radial fans."""
    angular_count = 3 * grid.angular_panels
    radial_count = grid.radial_panels
    total_mix = total_impurity = grid.tail_mass * 2 / 3
    for radius_index in range(radial_count):
        fan = masks[radius_index::radial_count]
        fixed = [fan.count(1 << label) for label in range(3)]
        forced = max(fixed)
        # Each fixed angular panel is forced throughout this radial shell.
        impurity = min(Fraction(2, 3), 1-Fraction(forced, angular_count))
        mix = min(Fraction(2, 3), 1-sum(Fraction(n, angular_count)**2 for n in fixed))
        shell_mass = grid.radial_weights[radius_index]
        total_mix += number(mix) * shell_mass
        total_impurity += number(impurity) * shell_mass
    if total_mix <= arb(61) / 200:
        return "circular-mixing"
    if total_impurity <= arb(61) / 200:
        return "circular-purity"
    return None


def make_grid(settings):
    return AssignmentGrid(radial_panels=settings["radial"], angular_panels=settings["angular"],
                          cutoff=settings["cutoff"], anchors=ANCHORS)


def priced_inputs(grid, box, head, minimum):
    reference = grid.reference_moments
    length = len(grid.feature_names)
    return (constraints(box, head, reference, length, minimum),
            *affine_objective(head, reference, length))


def origin_checks():
    s, slope = simplex_numbers()
    lo = s - 1 + number(RHO).acos() / arb.pi() + arb(1) / 24
    hi = (1-s) / 2 - arb(1) / 12
    assert lo > number(PRICE_BOUNDS[0]) and hi < number(PRICE_BOUNDS[1])
    assert 2 * (s-arb(1)/3) / number(RHO) - slope / number(RHO) > arb(2473) / 10000
    return s, slope


def run(settings, minimum, previous=None):
    grid = make_grid(settings)
    arrays = grid.midpoint_arrays()
    ranges = proposer_ranges(grid)
    moment_bounds, coordinate_prices = coordinate_bounds(
        grid, None if previous is None else previous["coordinate_prices"]
    )
    stability, slope = origin_checks()
    counts = Counter() if previous is None else Counter(previous["counts"])
    accepted = [] if previous is None else list(previous["prunes"])
    unresolved = []
    if previous is None:
        queue = deque([((), ROOT, bool(settings["focus"]))])
    else:
        queue = deque((tuple(tuple(step) for step in entry["path"]),
                       tuple(tuple(map(Fraction, bounds)) for bounds in entry["box"]),
                       False) for entry in previous["frontier"])
    focus = [Fraction(x) for x in settings["focus"]]
    while queue and counts["visited"] < settings["budget"]:
        path, box, priority = queue.popleft()
        counts["visited"] += 1
        head = restrict_head(moments(box), moment_bounds)
        reason = "priced-coordinate" if head is None else box_reason(box, head)
        witness = None
        if reason is None and (counts["dual_attempted"] < settings["dual"]
                               and len(path) >= settings["dual_depth"]):
            masks = winner_masks(grid, head)
            counts["winner_restrictions"] += sum(mask != 7 for mask in masks)
            reason = "winner-empty-cell" if 0 in masks else circular_exclusion(grid, masks)
            if reason is None:
                rows, coeff, constant = priced_inputs(grid, box, head, minimum)
                counts["dual_attempted"] += 1
                multipliers, prices = propose(arrays, coeff, rows, masks)
                lower = certify(grid, coeff, constant, rows, multipliers, prices, masks)
                if lower.is_finite() and ("best_priced_lower" not in counts or
                                          float(lower) > counts["best_priced_lower"]):
                    counts["best_priced_lower"] = float(lower)
                if lower.is_finite() and lower >= 0:
                    reason = "priced-signed-objective"
                elif settings["feasibility"]:
                    coeff = [arb(0)] * len(coeff)
                    constant = arb(0)
                    multipliers, prices = propose(arrays, coeff, rows, masks, ranges)
                    lower = certify(grid, coeff, constant, rows, multipliers, prices, masks)
                    if lower.is_finite() and lower > 0:
                        reason = "priced-infeasible"
                if reason is not None:
                    witness = {"multipliers": multipliers, "prices": prices, "lower": lower.str(15)}
        if reason is not None:
            counts[reason] += 1
            accepted.append({"path": path, "reason": reason, "witness": witness})
        elif len(path) >= settings["depth"]:
            unresolved.append((path, box))
        else:
            axis = choose_axis(box, len(path))
            preferred = int(focus[axis] >= sum(box[axis]) / 2) if priority else -1
            for side, child in enumerate(children(box, axis)):
                child_path = path + ((axis, side),)
                if side == preferred:
                    queue.appendleft((child_path, child, True))
                else:
                    queue.append((child_path, child, False))
    unresolved.extend((path, box) for path, box, _ in queue)
    return {
        "correlation": str(RHO), "anchors": list(map(str, ANCHORS)),
        "status": "excluded" if not unresolved else "incomplete",
        "scope": "right contacts at the target, with the stated mismatch cutoff",
        "min_mismatch": str(minimum), "settings": settings,
        "parameters": PARAMETERS, "root": encode(ROOT), "counts": dict(counts),
        "coordinate_bounds": [[str(lo), str(hi)] for lo, hi in moment_bounds],
        "coordinate_prices": coordinate_prices,
        "directed_interface_gap": "4/5 upper norm (SC4), local regret cutoff 2^-362 (SLR1)",
        "simplex_stability": stability.str(19), "simplex_scaled_slope": slope.str(19),
        "prunes": accepted,
        "frontier": [{"path": path, "box": encode(box)} for path, box in unresolved],
    }


def replay(record):
    """Check a complete partition of the root and replay every claimed prune."""
    if record["root"] != encode(ROOT) or record["correlation"] != str(RHO):
        raise ValueError("Receipt does not cover the expected root and correlation")
    if record["anchors"] != list(map(str, ANCHORS)):
        raise ValueError("Receipt uses the wrong anchor")
    minimum = Fraction(record["min_mismatch"])
    if not 0 <= minimum <= 1:
        raise ValueError("Invalid mismatch cutoff")
    origin_checks()
    grid = make_grid(record["settings"])
    moment_bounds, _ = coordinate_bounds(grid, record["coordinate_prices"])
    leaves = {}
    for entry in record["prunes"] + record["frontier"]:
        path = tuple(tuple(step) for step in entry["path"])
        if path in leaves:
            raise ValueError(f"Duplicate leaf {path}")
        leaves[path] = entry
    splits = {}
    for path in leaves:
        for i, (axis, side) in enumerate(path):
            if not (0 <= axis < len(ROOT) and side in (0, 1)):
                raise ValueError(f"Invalid subdivision {path}")
            prefix = path[:i]
            if prefix in leaves or splits.setdefault(prefix, axis) != axis:
                raise ValueError(f"Overlapping branches or incompatible splits at {prefix}")

    def check(path, box):
        if path in splits:
            axis = splits[path]
            for side, child in enumerate(children(box, axis)):
                check(path + ((axis, side),), child)
            return
        if path not in leaves:
            raise ValueError(f"Missing leaf {path}")
        entry = leaves[path]
        if "reason" not in entry:
            if entry["box"] != encode(box):
                raise ValueError(f"Incorrect frontier box {path}")
            return
        head = restrict_head(moments(box), moment_bounds)
        reason = entry["reason"]
        if reason == "priced-coordinate":
            valid = head is None
        elif head is None:
            valid = False
        elif reason in ("priced-signed-objective", "priced-infeasible"):
            masks = winner_masks(grid, head)
            rows, coeff, constant = priced_inputs(grid, box, head, minimum)
            witness = entry["witness"]
            multipliers, prices = witness["multipliers"], witness["prices"]
            if any(type(x) is not int or x < 0 for x in multipliers) or len(prices) != 3 or any(
                type(x) is not int for x in prices
            ):
                raise ValueError(f"Invalid directed multipliers at {path}")
            if reason == "priced-infeasible":
                bound = certify(grid, [arb(0)] * len(coeff), arb(0), rows, multipliers, prices, masks)
                valid = bound.is_finite() and bound > 0
            else:
                bound = certify(grid, coeff, constant, rows, multipliers, prices, masks)
                valid = bound.is_finite() and bound >= 0
        elif reason.startswith(("winner-", "circular-")):
            masks = winner_masks(grid, head)
            valid = reason == ("winner-empty-cell" if 0 in masks else circular_exclusion(grid, masks))
        else:
            valid = box_reason(box, head) == reason
        if not valid:
            raise ValueError(f"Failed directed replay at {path}")

    check((), ROOT)
    expected_status = "incomplete" if record["frontier"] else "excluded"
    if record["status"] != expected_status:
        raise ValueError("Status does not match the replayed frontier")
    return expected_status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radial", type=int, default=16)
    parser.add_argument("--angular", type=int, default=12)
    parser.add_argument("--cutoff", type=int, default=6)
    parser.add_argument("--budget", type=int, default=1023)
    parser.add_argument("--dual", type=int, default=32, help="maximum priced LP proposals")
    parser.add_argument("--dual-depth", type=int, default=4)
    parser.add_argument("--depth", type=int, default=14)
    parser.add_argument("--feasibility", action="store_true", help="also seek priced infeasibility cuts")
    parser.add_argument("--min-mismatch", type=Fraction, default=Fraction(0))
    parser.add_argument("--focus", type=Fraction, nargs=9, default=(),
                        help="visit the root branch containing this moment point first")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--resume", type=Path, help="replay and extend a receipt on its original grid")
    args = parser.parse_args()
    ctx.prec = PRECISION
    if args.verify is not None:
        result = json.loads(args.verify.read_text())
        print(json.dumps({"replay": replay(result), "frontier": len(result["frontier"])}))
        return
    if not 0 <= args.min_mismatch <= 1:
        parser.error("--min-mismatch must lie in [0,1]")
    if min(args.radial, args.angular, args.cutoff, args.budget) <= 0 or min(
        args.dual, args.dual_depth, args.depth) < 0:
        parser.error("grid sizes and budget must be positive, and search limits nonnegative")
    if any(not lo <= x <= hi for x, (lo, hi) in zip(args.focus, ROOT)):
        parser.error("--focus must lie in the root moment box")
    settings = {key: getattr(args, key) for key in
                ("radial", "angular", "cutoff", "budget", "dual", "dual_depth", "depth", "feasibility")}
    settings["focus"] = list(map(str, args.focus))
    previous = None
    minimum = args.min_mismatch
    if args.resume is not None:
        previous = json.loads(args.resume.read_text())
        replay(previous)
        minimum = Fraction(previous["min_mismatch"])
        settings = dict(previous["settings"], focus=[])
        settings["budget"] = previous["counts"]["visited"] + args.budget
        settings["dual"] = previous["counts"].get("dual_attempted", 0) + args.dual
        settings["depth"] = max(settings["depth"], args.depth)
    result = run(settings, minimum, previous)
    if args.output is not None:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], "counts": result["counts"],
                      "frontier": len(result["frontier"])}, sort_keys=True))


if __name__ == "__main__":
    main()
