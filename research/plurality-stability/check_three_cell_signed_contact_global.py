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
from three_cell_signed_contact_cuts import contact_rows, stability_cut_reasons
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
REGRET_PARAMETERS = ("regret_scale", "b01", "anisotropy", *PARAMETERS[3:])
REGRET_ROOT = (
    (Fraction(0), Fraction(3, 8)),
    (Fraction(-1, 4), Fraction(1, 4)),
    (Fraction(-9, 40), Fraction(3, 16)),
) + ROOT[3:]
NORMALIZED_LOCAL_RADIUS = Fraction(1, 6_400_000_000)


def root_box(settings):
    return REGRET_ROOT if settings.get("regret_coordinates") else ROOT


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


def centroid_entries(box, regret_coordinates=False):
    first, b, last = map(interval, box[:3])
    if not regret_coordinates:
        return first, b, last
    kappa = (arb(3) / (8 * arb.pi())).sqrt()
    return kappa - first + last, b, kappa - first - last


def regret_upper(box, regret_coordinates=False):
    kappa = (arb(3) / (8 * arb.pi())).sqrt()
    gap = (2 * number(box[0][1]) if regret_coordinates else
           2 * kappa - number(box[0][0] + box[2][0]))
    return max(arb(0), (3 * kappa * gap / 2).upper())


def moments(box, regret_coordinates=False):
    """Absolute raw Hermite moments, with the Procrustes gauge imposed."""
    a, b, d = centroid_entries(box, regret_coordinates)
    q = list(map(interval, box[3:]))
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


def box_reason(box, head, *, regret_coordinates=False, cheap=False):
    if regret_upper(box, regret_coordinates) <= number(NORMALIZED_LOCAL_RADIUS):
        return "signed-local-radius"
    a, b, d = centroid_entries(box, regret_coordinates)
    if regret_coordinates:
        t, _, anisotropy = map(interval, box[:3])
        kappa = (arb(3) / (8 * arb.pi())).sqrt()
        if square(b) + square(anisotropy) > 2 * kappa * t - square(t):
            return "regret-anisotropy"
        if a < 0 or d < 0:
            return "gauge-psd"
    if a * d - square(b) < 0:
        return "gauge-psd"
    w1 = 3 * (square(a) + 2 * square(b) + square(d)) / 2
    if w1 < arb(2473) / 10000:
        return "contact-first-moment"
    if w1 > 9 / (8 * arb.pi()):
        return "first-moment-maximum"
    if cheap:
        return None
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
    fixed_bound: arb | None = None
    weight_coefficients: tuple = (Fraction(0), Fraction(0))
    weight_boxes: tuple | None = None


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


def constraints(box, head, reference, length, min_mismatch, *, shared=False, regret_coordinates=False):
    rows = []

    def add(entries, bound):
        rows.append(Inequality(vector(length, entries), number(bound)))

    root_three = arb(3).sqrt()
    layout = (
        {0: 1}, {1: 1}, {6: 1/root_three, 11: -1/root_three},
        {2: 1}, {3: 1}, {4: 1}, {7: 1}, {8: 1}, {9: 1},
    )
    offsets = [arb(0)] * len(layout)
    if regret_coordinates:
        offsets[0] = (arb(3) / (8 * arb.pi())).sqrt()
        layout = ({0: -arb(1)/2, 6: -1/(2*root_three), 11: 1/(2*root_three)},
                  layout[1],
                  {0: arb(1)/2, 6: -1/(2*root_three), 11: 1/(2*root_three)},
                  *layout[3:])
    for entries, offset, (lo, hi) in zip(layout, offsets, box):
        add(entries, number(hi) - offset)
        add({i: -x for i, x in entries.items()}, offset - number(lo))
    rotation = {1: 1, 5: -1/root_three, 10: 1/root_three}
    add(rotation, 0)
    add({i: -x for i, x in rotation.items()}, 0)
    if min_mismatch:
        add({15: -1}, -min_mismatch)
    with ctx.workprec(448):
        kappa = (arb(3) / (8 * arb.pi())).sqrt()
        trace_cap = 2 * kappa - 2 * number(NORMALIZED_LOCAL_RADIUS) / (3 * kappa)
    add({0: 1, 6: 1/root_three, 11: -1/root_three}, trace_cap)
    w1, w2 = sums_by_degree(subtract(head, reference))
    if shared:
        a, b, d = centroid_entries(box, regret_coordinates)
        w1_gauge = 3 * (square(a - kappa) + 2 * square(b) + square(d - kappa)) / 2
        regret_cap = regret_upper(box, regret_coordinates)
        lower = max(arb(0), w1.lower(), w1_gauge.lower())
        upper = max(lower, min(w1.upper(), w1_gauge.upper(), 2 * regret_cap))
        w1 = lower.union(upper)
    if regret_coordinates:
        low = max(arb(0), w2.lower())
        w2 = low.union(max(low, min(w2.upper(), 64 * regret_upper(box, True))))
    weight_boxes = (w1, w2)
    positions = {"mismatch": 15, "score_loss": 17, "scaled_slope": 18}
    positions.update({("anchor_loss", anchor): 19+i for i, anchor in enumerate(ANCHORS)})
    # Every projected row is nonnegative. Maximize its omitted box-dependent
    # transfer weights separately in this row, then price the remaining terms.
    for cut in contact_rows(2, ANCHORS, last_chord=6):
        fixed_bound = number(cut.constant)
        bound = fixed_bound
        entries = {}
        weights = [Fraction(0), Fraction(0)]
        for key, coefficient in cut.coefficients.items():
            if key in positions:
                entries[positions[key]] = -coefficient
            else:
                degree = key[1]
                weights[degree-1] = coefficient
                bound += (number(coefficient) * weight_boxes[degree-1]).upper()
        rows.append(Inequality(vector(length, entries), bound, fixed_bound if shared else None,
                               tuple(weights), weight_boxes if shared else None))
    add({16: -1, 17: Fraction(1, 21)}, 0)
    return rows


def weighted_budget(rows, multipliers):
    """Charge the same omitted weights after combining the row multipliers."""
    fixed = arb(0)
    weights = [Fraction(0), Fraction(0)]
    boxes = None
    for row, raw in zip(rows, multipliers, strict=True):
        if not raw:
            continue
        scale = Fraction(raw, DENOMINATOR)
        if row.fixed_bound is None:
            fixed += number(scale) * row.bound
        else:
            fixed += number(scale) * row.fixed_bound
            weights = [x + scale * y for x, y in zip(weights, row.weight_coefficients)]
            boxes = row.weight_boxes
    if boxes is not None:
        fixed += sum((number(c) * w).upper() for c, w in zip(weights, boxes))
    return fixed


def assignment_support(grid, coeff, rows, multipliers, prices, allowed=None, *, refinement=None):
    adjusted = list(coeff)
    for row, raw in zip(rows, multipliers, strict=True):
        if raw:
            scale = number(Fraction(raw, DENOMINATOR))
            adjusted = [a + scale * b for a, b in zip(adjusted, row.coefficients)]
    price_vector = [number(Fraction(p, DENOMINATOR)) for p in prices]
    options = {}
    if refinement is not None:
        if len(refinement) != 2 or any(type(x) is not int or x < 0 for x in refinement):
            raise ValueError("Invalid directed support refinement")
        options = dict(support_depth=refinement[0], support_budget=refinement[1])
    return grid.dual_lower(adjusted, label_prices=price_vector, allowed=allowed, **options)


def certify(grid, coeff, constant, rows, multipliers, prices, allowed, *, refinement=None):
    return (constant + assignment_support(grid, coeff, rows, multipliers, prices, allowed,
                                          refinement=refinement)
            - weighted_budget(rows, multipliers))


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


def prepare_head(box, bounds, reference, regret_coordinates=False):
    head = restrict_head(moments(box, regret_coordinates), bounds)
    if head is None or not regret_coordinates:
        return head
    radius = (5 * regret_upper(box, True).sqrt()).upper()
    for row, simplex in zip(head, reference, strict=True):
        for j in range(2, 5):
            lo = max(row[j].lower(), (simplex[j] - radius).lower())
            hi = min(row[j].upper(), (simplex[j] + radius).upper())
            if lo > hi:
                return None
            row[j] = lo.union(hi)
    return head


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


def grid_spec(settings):
    return tuple(settings[key] for key in ("radial", "angular", "cutoff"))


def grid_for_spec(spec):
    if (len(spec) != 3 or any(type(x) is not int or x <= 0 for x in spec)):
        raise ValueError("Invalid directed proof grid")
    return make_grid(dict(zip(("radial", "angular", "cutoff"), spec, strict=True)))


def priced_inputs(grid, box, head, minimum, *, shared=False, regret_coordinates=False):
    reference = grid.reference_moments
    length = len(grid.feature_names)
    return (constraints(box, head, reference, length, minimum, shared=shared,
                        regret_coordinates=regret_coordinates),
            *affine_objective(head, reference, length))


def origin_checks():
    s, slope = simplex_numbers()
    lo = s - 1 + number(RHO).acos() / arb.pi() + arb(1) / 24
    hi = (1-s) / 2 - arb(1) / 12
    assert lo > number(PRICE_BOUNDS[0]) and hi < number(PRICE_BOUNDS[1])
    assert 2 * (s-arb(1)/3) / number(RHO) - slope / number(RHO) > arb(2473) / 10000
    return s, slope


@dataclass(frozen=True)
class CachedWitness:
    multipliers: tuple
    prices: tuple
    support: arb
    proof_grid: tuple | None

    def lower(self, rows):
        return self.support - weighted_budget(rows, self.multipliers)

    def proof(self, lower):
        witness = {"multipliers": self.multipliers, "prices": self.prices,
                   "lower": lower.str(15), "mask": "all", "shared": True}
        if self.proof_grid is not None:
            witness["proof_grid"] = self.proof_grid
        return witness


def valid_prices(multipliers, prices, row_count):
    return (len(multipliers) == row_count and len(prices) == 3
            and all(type(x) is int and x >= 0 for x in multipliers)
            and all(type(x) is int for x in prices))


class WitnessBank:
    """Cache unrestricted zero-objective support values independently of the box."""

    def __init__(self, grid, capacity, proof_grid=None):
        self.grid = grid
        self.proof_grid = proof_grid
        self.capacity = capacity
        self.zero = vector(len(grid.feature_names), {})
        self.entries = {}
        self.hits = Counter()

    def touch(self, multipliers, prices):
        self.hits[tuple(multipliers), tuple(prices)] += 1

    def add(self, rows, multipliers, prices):
        key = tuple(multipliers), tuple(prices)
        if key in self.entries:
            return self.entries[key]
        if not self.capacity or not any(multipliers) or not valid_prices(*key, len(rows)):
            return None
        support = assignment_support(self.grid, self.zero, rows, *key)
        if not support.is_finite():
            return None
        entry = CachedWitness(*key, support, self.proof_grid)
        self.entries[key] = entry
        if len(self.entries) > self.capacity:
            # Successful columns survive a batch of unsuccessful fresh proposals.
            evict = min((key for key in self.entries if key != (entry.multipliers, entry.prices)),
                        key=lambda candidate: self.hits[candidate])
            self.entries.pop(evict)
        return entry

    def best(self, rows, limit=1):
        scored = [(entry, entry.lower(rows)) for entry in self.entries.values()]
        return sorted(scored, key=lambda x: float(x[1].lower()), reverse=True)[:limit]


def axis_from_witness(box, depth, bank, rows, inputs, get_head, root, chart, axis_budget):
    fallback = choose_axis(box, depth)
    if not bank.entries or not axis_budget or depth % 6 == 5:
        return fallback
    top = [entry for entry, _ in bank.best(rows, limit=2)]
    width_order = sorted(range(len(box)), key=lambda j: (box[j][1] - box[j][0])
                         / (root[j][1] - root[j][0]), reverse=True)
    order = list(dict.fromkeys([fallback, *width_order]))[:axis_budget]
    scores = []
    for axis in order:
        bounds = []
        for child in children(box, axis):
            head = get_head(child)
            if head is None or box_reason(child, head, regret_coordinates=chart, cheap=True):
                bounds.append(float("inf"))
                continue
            child_rows = inputs(child, head)[0]
            bounds.append(max(float(entry.lower(child_rows).lower()) for entry in top))
        scores.append((sum(x > 0 for x in bounds), min(bounds), max(bounds)))
    return order[max(range(len(scores)), key=scores.__getitem__)]


class Frontier:
    """Keep actual shallowest-first order after adding new children."""

    def __init__(self, nodes, adaptive):
        self.adaptive = adaptive
        self.levels = {}
        for node in nodes:
            self.append(node)

    def append(self, node):
        path, _, focus = node
        key = (not focus, len(path) if self.adaptive else 0)
        self.levels.setdefault(key, deque()).append(node)

    def pop(self):
        key = min(self.levels)
        level = self.levels[key]
        item = level.popleft()
        if not level:
            del self.levels[key]
        return item

    def __bool__(self):
        return bool(self.levels)

    def __iter__(self):
        return (node for key in sorted(self.levels) for node in self.levels[key])


def run(settings, minimum, previous=None, seeds=(), shard=None):
    ctx.prec = PRECISION
    base_grid = make_grid(settings)
    chosen_grid = settings.get("proof_grid")
    proof_grid = None if chosen_grid is None or tuple(chosen_grid) == grid_spec(settings) else tuple(chosen_grid)
    grid = base_grid if proof_grid is None else grid_for_spec(proof_grid)
    adaptive = settings.get("strategy") == "adaptive"
    chart = settings.get("regret_coordinates", False)
    root = root_box(settings)
    if adaptive:
        from three_cell_signed_contact_search import DualProposer
        proposer = DualProposer(grid, DENOMINATOR)
    else:
        arrays = grid.midpoint_arrays()
        ranges = proposer_ranges(grid)
    moment_bounds, coordinate_prices = coordinate_bounds(
        base_grid, None if previous is None else previous["coordinate_prices"]
    )
    stability, slope = origin_checks()
    counts = Counter() if previous is None else Counter(previous["counts"])
    accepted = [] if previous is None else list(previous["prunes"])
    unresolved = []
    bank = WitnessBank(grid, settings.get("reuse", 0) if adaptive else 0, proof_grid)

    def inputs(box, head):
        return priced_inputs(grid, box, head, minimum, shared=adaptive, regret_coordinates=chart)

    def get_head(box):
        return prepare_head(box, moment_bounds, grid.reference_moments, chart)

    if bank.capacity:
        root_rows = inputs(root, moments(root, chart))[0]
        for entry in [*accepted, *seeds]:
            if entry["reason"] == "priced-infeasible":
                trial = entry["witness"]
                bank.touch(trial["multipliers"], trial["prices"])
                bank.add(root_rows, trial["multipliers"], trial["prices"])
    if previous is None:
        queue = deque([((), root, bool(settings["focus"]))])
    else:
        queue = deque((tuple(tuple(step) for step in entry["path"]),
                       tuple(tuple(map(Fraction, bounds)) for bounds in entry["box"]),
                       False) for entry in previous["frontier"])
    if adaptive and previous is not None:
        queue = deque(sorted(queue, key=lambda node: len(node[0])))
    if shard is not None:
        queue = deque(node for i, node in enumerate(queue) if i % shard[1] == shard[0])
    focus = [Fraction(x) for x in settings["focus"]]
    if adaptive and previous is not None and bank.entries and settings.get("sweep", True):
        pending = deque()
        while queue:
            path, box, priority = queue.popleft()
            counts["sweep_checked"] += 1
            head = get_head(box)
            if head is not None:
                rows = inputs(box, head)[0]
                entry, lower = bank.best(rows)[0]
                if lower > 0:
                    counts["reuse_pruned"] += 1
                    counts["sweep_pruned"] += 1
                    counts["priced-infeasible"] += 1
                    counts[f"priced_prune_depth_{len(path)}"] += 1
                    accepted.append({"path": path, "reason": "priced-infeasible",
                                     "witness": entry.proof(lower)})
                    bank.touch(entry.multipliers, entry.prices)
                    continue
            pending.append((path, box, priority))
        queue = pending
    queue = Frontier(queue, adaptive)
    while queue and counts["visited"] < settings["budget"]:
        path, box, priority = queue.pop()
        depth = len(path)
        counts["visited"] += 1
        head = get_head(box)
        reason = "priced-coordinate" if head is None else box_reason(box, head, regret_coordinates=chart)
        geometry_mode = None
        if reason is None and settings.get("d3"):
            reason = geometry_reason(box, chart, "d3", d3=True)
            if reason is not None:
                geometry_mode = "d3"
        if reason is None and settings.get("geometry"):
            reason = geometry_reason(box, chart, "direct")
            if reason is not None:
                geometry_mode = "direct"
            elif not chart:
                reason = geometry_reason(box, chart, "projected-sharp")
                if reason is not None:
                    geometry_mode = "projected-sharp"
        witness = None
        rows = None
        if reason is None and (bank.entries or counts["dual_attempted"] < settings["dual"]):
            rows, coeff, constant = inputs(box, head)
            if bank.entries:
                counts["reuse_checked"] += 1
                for entry, lower in bank.best(rows):
                    if lower > 0:
                        reason, witness = "priced-infeasible", entry.proof(lower)
                        counts["reuse_pruned"] += 1
                        bank.touch(entry.multipliers, entry.prices)
        if reason is None and (counts["dual_attempted"] < settings["dual"]
                               and len(path) >= settings["dual_depth"]):
            masks = winner_masks(grid, head)
            counts["winner_restrictions"] += sum(mask != 7 for mask in masks)
            reason = "winner-empty-cell" if 0 in masks else circular_exclusion(grid, masks)
            if reason is None:
                if rows is None:
                    rows, coeff, constant = inputs(box, head)
                counts["dual_attempted"] += 1
                counts[f"dual_depth_{depth}"] += 1
                candidates = [("priced-signed-objective", coeff, constant)]
                if settings["feasibility"]:
                    candidates.append(("priced-infeasible", bank.zero, arb(0)))
                if adaptive:
                    candidates.reverse()
                for kind, objective, offset in candidates:
                    if adaptive:
                        multipliers, prices = proposer.propose(
                            objective, rows, masks, cut_limit=settings["cut_limit"])
                    else:
                        multipliers, prices = propose(arrays, objective, rows, masks,
                                                      ranges if kind == "priced-infeasible" else None)
                    refinement = settings.get("support_refinement")
                    lower = certify(grid, objective, offset, rows, multipliers, prices, masks,
                                    refinement=refinement)
                    if kind == "priced-infeasible" and adaptive:
                        bank.add(rows, multipliers, prices)
                    if lower.is_finite() and (kind == "priced-infeasible" and lower > 0
                                              or kind == "priced-signed-objective" and lower >= 0):
                        reason = kind
                        witness = {"multipliers": multipliers, "prices": prices, "lower": lower.str(15),
                                   "shared": adaptive}
                        if proof_grid is not None:
                            witness["proof_grid"] = proof_grid
                        if refinement is not None:
                            witness["support_refinement"] = refinement
                        counts["fresh_pruned"] += 1
                        if kind == "priced-infeasible":
                            bank.touch(multipliers, prices)
                        break
        if reason is not None:
            counts[reason] += 1
            if witness is not None:
                counts[f"priced_prune_depth_{depth}"] += 1
            prune = {"path": path, "reason": reason, "witness": witness}
            if geometry_mode is not None:
                prune["geometry"] = geometry_mode
            if proof_grid is not None and reason.startswith(("winner-", "circular-")):
                prune["proof_grid"] = proof_grid
            accepted.append(prune)
        elif depth >= settings["depth"]:
            unresolved.append((path, box))
        else:
            if adaptive and rows is not None:
                axis = axis_from_witness(box, depth, bank, rows, inputs, get_head, root, chart,
                                         settings["axis_probes"])
            else:
                axis = choose_axis(box, depth)
            preferred = int(focus[axis] >= sum(box[axis]) / 2) if priority else -1
            for side, child in enumerate(children(box, axis)):
                child_path = path + ((axis, side),)
                if side == preferred:
                    queue.append((child_path, child, True))
                else:
                    queue.append((child_path, child, False))
    unresolved.extend((path, box) for path, box, _ in queue)
    return {
        "correlation": str(RHO), "anchors": list(map(str, ANCHORS)),
        "status": "excluded" if not unresolved else "incomplete",
        "scope": ("right contacts at the target, with the stated mismatch cutoff"
                  + (", restricted to simultaneous D3 representatives" if settings.get("d3") else "")),
        "min_mismatch": str(minimum), "settings": settings,
        "parameters": REGRET_PARAMETERS if chart else PARAMETERS, "root": encode(root), "counts": dict(counts),
        "coordinate_bounds": [[str(lo), str(hi)] for lo, hi in moment_bounds],
        "coordinate_prices": coordinate_prices,
        "directed_interface_gap": "4/5 upper norm (SC4), local regret cutoff 1/6400000000 (normalized local bound)",
        "simplex_stability": stability.str(19), "simplex_scaled_slope": slope.str(19),
        "prunes": accepted,
        "frontier": [{"path": path, "box": encode(box)} for path, box in unresolved],
        **({key:previous[key] for key in ("coupled_models","coupled_groups") if key in previous}
           if previous is not None else {}),
    }


def parallel_resume(settings, minimum, previous, seeds, workers):
    from concurrent.futures import ProcessPoolExecutor

    original = Counter(previous["counts"])
    old_prunes = len(previous["prunes"])
    visits = settings["budget"] - original["visited"]
    trials = settings["dual"] - original["dual_attempted"]

    def share(total, i):
        return total // workers + int(i < total % workers)

    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = []
        for i in range(workers):
            task_settings = dict(settings, budget=original["visited"] + share(visits, i),
                                 dual=original["dual_attempted"] + share(trials, i))
            futures.append(pool.submit(run, task_settings, minimum, previous, seeds, (i, workers)))
        parts = [future.result() for future in futures]

    counts = original.copy()
    prunes = list(previous["prunes"])
    frontier = []
    for part in parts:
        counts.update({key: value - original[key] for key, value in part["counts"].items()})
        prunes.extend(part["prunes"][old_prunes:])
        frontier.extend(part["frontier"])
    result = dict(parts[0], settings=settings, counts=dict(counts), prunes=prunes,
                  frontier=frontier, status="incomplete" if frontier else "excluded")
    return result


def geometry_reason(box, chart, mode, *, witness=None, d3=False):
    from three_cell_signed_contact_geometry import centroid_reason, quadratic_geometry_reason

    if mode in ("d3", "projected-sharp", "projected-joint"):
        from check_three_cell_signed_contact_projection import (
            deserialize_proof, joint_cut, joint_excludes, outside_wedge, sharp_reason,
        )
        if chart:
            raise ValueError("Projected proof uses the original centroid coordinates")
        if mode == "d3":
            if not d3:
                raise ValueError("D3 prune outside a representative cover")
            return "centroid-d3-wedge" if outside_wedge(box) else None
        if mode == "projected-sharp":
            return "projected-centroid-second-moment" if sharp_reason(box) is not None else None
        direction, scores = deserialize_proof(witness)
        return ("projected-quadratic-support"
                if joint_excludes(box, joint_cut(direction, scores)) else None)

    if mode not in ("centroid", "quadratic", "direct"):
        raise ValueError(f"Unknown projected proof mode {mode!r}")
    if mode != "quadratic":
        reason = centroid_reason(*centroid_entries(box, chart))
        if reason is not None or mode == "centroid":
            return reason
    return quadratic_geometry_reason(moments(box, chart))


def replay(record):
    """Check a complete partition of the root and replay every claimed prune."""
    chart = record["settings"].get("regret_coordinates", False)
    root = root_box(record["settings"])
    if record["root"] != encode(root) or record["correlation"] != str(RHO):
        raise ValueError("Receipt does not cover the expected root and correlation")
    if record["anchors"] != list(map(str, ANCHORS)):
        raise ValueError("Receipt uses the wrong anchor")
    minimum = Fraction(record["min_mismatch"])
    if not 0 <= minimum <= 1:
        raise ValueError("Invalid mismatch cutoff")
    origin_checks()
    base_grid = make_grid(record["settings"])
    base_spec = grid_spec(record["settings"])
    grids = {base_spec: base_grid}
    moment_bounds, _ = coordinate_bounds(base_grid, record["coordinate_prices"])

    def proof_grid(selected):
        key = base_spec if selected is None else tuple(selected)
        if key not in grids:
            grids[key] = grid_for_spec(key)
        return key, grids[key]

    leaves = {}
    for entry in record["prunes"] + record["frontier"]:
        path = tuple(tuple(step) for step in entry["path"])
        if path in leaves:
            raise ValueError(f"Duplicate leaf {path}")
        leaves[path] = entry
    splits = {}
    unmasked_supports = {}
    if "coupled_groups" in record:
        from check_three_cell_signed_contact_reuse import spatial_sources

        group_sources = spatial_sources(record)
    group_cache = {}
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
        reason = entry["reason"]
        if entry.get("geometry") == "coupled-group":
            from check_three_cell_signed_contact_reuse import group_check

            index = entry["witness"]["group"]
            groups = record.get("coupled_groups", [])
            if chart or reason!="coupled-group" or type(index) is not int or not 0<=index<len(groups):
                raise ValueError(f"Invalid spatial group at {path}")
            if index not in group_cache:
                group_cache[index] = group_check(groups[index],record["coupled_models"],group_sources)
            if not group_cache[index].covers(box):
                raise ValueError(f"Failed spatial group replay at {path}")
            return
        if entry.get("geometry") == "coupled-spatial":
            from check_three_cell_signed_contact_coupled import verify_exclusion

            proof = entry["witness"]
            models = record.get("coupled_models", [])
            index = proof["model"]
            if chart or reason!="coupled-spatial" or type(index) is not int or not 0<=index<len(models):
                raise ValueError(f"Invalid spatial proof at {path}")
            if not verify_exclusion(box,**models[index],ray=proof["ray"])<0:
                raise ValueError(f"Failed directed spatial replay at {path}")
            return
        if "geometry" in entry:
            valid = geometry_reason(box, chart, entry["geometry"], witness=entry.get("witness"),
                                    d3=record["settings"].get("d3") is True) == reason
            if not valid:
                raise ValueError(f"Failed directed replay at {path}")
            return
        head = prepare_head(box, moment_bounds, base_grid.reference_moments, chart)
        if reason == "priced-coordinate":
            valid = head is None
        elif head is None:
            valid = False
        elif reason in ("priced-signed-objective", "priced-infeasible"):
            witness = entry["witness"]
            spec, grid = proof_grid(witness.get("proof_grid"))
            refinement = witness.get("support_refinement")
            masks = None if witness.get("mask") == "all" else winner_masks(grid, head)
            rows, coeff, constant = priced_inputs(grid, box, head, minimum,
                                                   shared=witness.get("shared", False),
                                                   regret_coordinates=chart)
            multipliers, prices = witness["multipliers"], witness["prices"]
            if not valid_prices(multipliers, prices, len(rows)):
                raise ValueError(f"Invalid directed multipliers at {path}")
            if reason == "priced-infeasible":
                zero = vector(len(coeff), {})
                if masks is None:
                    key = spec, tuple(multipliers), tuple(prices), tuple(refinement or ())
                    if key not in unmasked_supports:
                        unmasked_supports[key] = assignment_support(
                            grid, zero, rows, multipliers, prices, refinement=refinement)
                    bound = unmasked_supports[key] - weighted_budget(rows, multipliers)
                else:
                    bound = certify(grid, zero, arb(0), rows, multipliers, prices, masks,
                                    refinement=refinement)
                valid = bound.is_finite() and bound > 0
            else:
                bound = certify(grid, coeff, constant, rows, multipliers, prices, masks,
                                refinement=refinement)
                valid = bound.is_finite() and bound >= 0
        elif reason.startswith(("winner-", "circular-")):
            _, grid = proof_grid(entry.get("proof_grid"))
            masks = winner_masks(grid, head)
            valid = reason == ("winner-empty-cell" if 0 in masks else circular_exclusion(grid, masks))
        else:
            valid = box_reason(box, head, regret_coordinates=chart) == reason
        if not valid:
            raise ValueError(f"Failed directed replay at {path}")

    check((), root)
    expected_status = "incomplete" if record["frontier"] else "excluded"
    if record["status"] != expected_status:
        raise ValueError("Status does not match the replayed frontier")
    return expected_status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radial", type=int, default=16)
    parser.add_argument("--angular", type=int, default=12)
    parser.add_argument("--cutoff", type=int, default=6)
    parser.add_argument("--proof-grid", type=int, nargs=3, metavar=("RADIAL", "ANGULAR", "CUTOFF"),
                        help="certify new priced and winner witnesses on a separate grid")
    parser.add_argument("--support-refinement", type=int, nargs=2, metavar=("DEPTH", "BUDGET"),
                        help="selectively refine ambiguous panels for each fresh witness")
    parser.add_argument("--budget", type=int, default=1023)
    parser.add_argument("--dual", type=int, default=32, help="maximum priced LP proposals")
    parser.add_argument("--dual-depth", type=int)
    parser.add_argument("--strategy", choices=("adaptive", "width"), default="adaptive")
    parser.add_argument("--reuse", type=int, default=16, help="size of the unrestricted witness bank")
    parser.add_argument("--axis-probes", type=int, default=4, help="number of split axes to score")
    parser.add_argument("--cut-limit", type=int, default=0,
                        help="aggregate LP cut limit, zero uses the direct LP")
    parser.add_argument("--seed", type=Path, help="reuse trials from an earlier receipt")
    parser.add_argument("--regret-coordinates", action="store_true",
                        help="split the aligned regret rather than the first centroid diagonal")
    parser.add_argument("--depth", type=int, default=14)
    parser.add_argument("--feasibility", action=argparse.BooleanOptionalAction, default=True,
                        help="seek priced infeasibility cuts")
    parser.add_argument("--min-mismatch", type=Fraction, default=Fraction(0))
    parser.add_argument("--focus", type=Fraction, nargs=9, default=(),
                        help="visit the root branch containing this moment point first")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--resume", type=Path, help="replay and extend a receipt on its original grid")
    parser.add_argument("--sweep", action=argparse.BooleanOptionalAction, default=True,
                        help="check the entire resumed frontier against inherited witnesses first")
    parser.add_argument("--geometry", action="store_true", help="use directed moment geometry at each box")
    parser.add_argument("--workers", type=int, default=1,
                        help="divide the resumed frontier among this many processes")
    args = parser.parse_args()
    ctx.prec = PRECISION
    if args.verify is not None:
        result = json.loads(args.verify.read_text())
        print(json.dumps({"replay": replay(result), "frontier": len(result["frontier"])}))
        return
    if not 0 <= args.min_mismatch <= 1:
        parser.error("--min-mismatch must lie in [0,1]")
    if args.dual_depth is None:
        args.dual_depth = 0 if args.strategy == "adaptive" else 4
    if min(args.radial, args.angular, args.cutoff, args.budget) <= 0 or min(
        args.dual, args.dual_depth, args.depth, args.reuse, args.axis_probes, args.cut_limit) < 0:
        parser.error("grid sizes and budget must be positive, and search limits nonnegative")
    if args.proof_grid is not None and min(args.proof_grid) <= 0:
        parser.error("--proof-grid requires three positive integers")
    if any(not lo <= x <= hi for x, (lo, hi) in zip(args.focus, REGRET_ROOT if args.regret_coordinates else ROOT)):
        parser.error("--focus must lie in the root moment box")
    settings = {key: getattr(args, key) for key in
                ("radial", "angular", "cutoff", "budget", "dual", "dual_depth", "depth", "feasibility",
                 "strategy", "reuse", "axis_probes", "cut_limit", "regret_coordinates")}
    settings["focus"] = list(map(str, args.focus))
    settings["proof_grid"] = args.proof_grid
    settings["geometry"] = args.geometry
    settings["sweep"] = args.sweep
    if args.support_refinement is not None and min(args.support_refinement) < 0:
        parser.error("--support-refinement requires two nonnegative integers")
    settings["support_refinement"] = args.support_refinement
    previous = None
    minimum = args.min_mismatch
    if args.resume is not None:
        previous = json.loads(args.resume.read_text())
        replay(previous)
        minimum = Fraction(previous["min_mismatch"])
        settings = dict(settings, focus=[], **{key: previous["settings"][key]
                                                for key in ("radial", "angular", "cutoff")})
        settings["regret_coordinates"] = previous["settings"].get("regret_coordinates", False)
        if previous["settings"].get("d3") is True:
            settings["d3"] = True
        if args.proof_grid is None:
            settings["proof_grid"] = previous["settings"].get("proof_grid")
        settings["budget"] = previous["counts"]["visited"] + args.budget
        settings["dual"] = previous["counts"].get("dual_attempted", 0) + args.dual
        settings["depth"] = max(previous["settings"]["depth"], args.depth)
    seeds = []
    if args.seed is not None:
        seed = json.loads(args.seed.read_text())
        if (seed["correlation"] != str(RHO) or seed["anchors"] != list(map(str, ANCHORS)) or
                Fraction(seed["min_mismatch"]) != minimum):
            parser.error("--seed must use the same correlation, anchors and mismatch")
        seeds = seed["prunes"]
    if args.workers < 1 or args.workers > 1 and previous is None:
        parser.error("--workers greater than one requires --resume")
    settings["workers"] = args.workers
    result = (run(settings, minimum, previous, seeds) if args.workers == 1
              else parallel_resume(settings, minimum, previous, seeds, args.workers))
    if args.output is not None:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], "counts": result["counts"],
                      "frontier": len(result["frontier"])}, sort_keys=True))


if __name__ == "__main__":
    main()
