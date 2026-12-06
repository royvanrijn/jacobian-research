"""Floating-point experiment for the joint allocation in ST23–ST27.

Use the Gaussian-mass midpoint of eleven annuli in the .995 fixture.
Perturb the two spectator widths by opposite multiples of x - 1/3;
this perturbation preserves balance on the full fixture. The sample
uses fixed matrix tangents and an outer Gram polytope, but tests
prefixes at finitely many angles and uses floating-point quadrature.
Its reserve values do not certify a continuous radial comparison.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, lil_matrix, vstack
from scipy.spatial import HalfspaceIntersection

FIXTURE = Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")
ANNULI = (69, 72, 75, 76, 77, 78, 79, 80, 82, 84, 86)
ASYMMETRY = 0.075
RATE = 0.995
RADIAL_SCALE = 1 - RATE**2
OBJECTIVE_SCALE = 1e5
CUTOFF_SHARE = 0.024
TRANSPORT_SHARES = ((1.0, 1.0), (0.5, 1.0), (1.0, 0.5))
QUAD_NODES, QUAD_WEIGHTS = leggauss(24)

LABEL_VECTORS = np.array([
    [np.sqrt(2 / 3), 0],
    [-1 / np.sqrt(6), 1 / np.sqrt(2)],
    [-1 / np.sqrt(6), -1 / np.sqrt(2)],
])


@dataclass
class Strategy:
    source: int
    target: int
    kind: str
    capacities: np.ndarray
    constant: float
    head_cost: np.ndarray
    head_weight: np.ndarray | None
    prefix_cost: list[tuple[int, int, np.ndarray]]


def angle_weight(turns):
    return 2 * np.pi * np.sin(2 * np.pi * turns)


def integral(function, start, stop):
    """Gauss–Legendre estimate, zero for an empty integration interval."""
    length = np.maximum(np.asarray(stop) - start, 0)
    points = np.asarray(start)[..., None] + length[..., None] * (1 + QUAD_NODES) / 2
    return (function(points) * QUAD_WEIGHTS).sum(axis=-1) * length / 2


def prefix_integral(weight, short_width, angles):
    below_cap = np.minimum(angles, short_width)
    return (
        integral(lambda turns: weight(turns) * turns**2, 0, below_cap)
        + integral(lambda turns: weight(turns) * short_width**2, short_width, angles)
    )


def reserve_prefix(concentration, short_width, angles):
    def weight(turns):
        return concentration * np.exp(concentration * (np.cos(2 * np.pi * turns) - 1)) * angle_weight(turns)

    return prefix_integral(weight, short_width, angles)


def transport_coefficients(concentration, narrow, wide, angles):
    """Return the sampled normalized W, C and signed-demand density prefix."""
    shift = (wide - narrow) / 2
    phase_limit = min(narrow + wide, 2 - narrow - wide) / 2
    cutoff = CUTOFF_SHARE * (phase_limit - shift)
    first_angle = shift + cutoff

    def tilt(turns):
        return concentration * np.exp(concentration * (np.cos(2 * np.pi * turns) - 1))

    width = phase_limit - shift
    final_kernel = np.exp(-2 * concentration)
    numerator = (
        integral(lambda turns: (turns - shift) * angle_weight(turns) * tilt(turns), first_angle, phase_limit)
        + width * (np.exp(concentration * (np.cos(2 * np.pi * phase_limit) - 1)) - final_kernel)
    )
    denominator = (
        integral(lambda turns: (turns - shift) * angle_weight(turns), first_angle, phase_limit)
        + width * (1 + np.cos(2 * np.pi * phase_limit))
    )
    first = numerator / denominator
    at_cutoff = np.cos(2 * np.pi * first_angle)
    anchor = np.exp(concentration * (at_cutoff - 1)) - final_kernel - first * (1 + at_cutoff)

    def positive_primitive(turns):
        return np.maximum(integral(
            lambda angle: (tilt(angle) - first) * angle_weight(angle) * (angle - shift),
            first_angle,
            shift + turns,
        ), 0)

    # In a transport interval v <= h - shift <= min(narrow, 1 - narrow).
    demand = 2 * integral(positive_primitive, cutoff, np.minimum(angles, width))
    return first, anchor, demand


def weak_coefficients(concentration, narrow, wide):
    """Numerical ST6 alternative from the existing box-shape two-mode extraction."""
    first_cos = np.cos(np.pi * narrow)
    second_cos = np.cos(np.pi * wide)

    def alpha(cosine):
        return np.minimum(2 * (1 + cosine), (1 - cosine**2) / cosine)

    def shape(cosine):
        return np.maximum((1 - cosine) / (2 * (1 + cosine)), cosine / (1 + cosine))

    first_shape, second_shape = shape(first_cos), shape(second_cos)
    curvature = np.minimum(
        np.maximum.reduce([
            alpha(first_cos) * second_cos,
            alpha(second_cos) * first_cos,
            (1 - first_cos * second_cos) / (first_shape + second_shape - first_shape * second_shape),
        ]),
        np.maximum(
            second_cos / first_cos * (1 - first_cos**2),
            first_cos / second_cos * (1 - second_cos**2),
        ),
    )
    tangent = -curvature / 4
    reflection_end = np.cos(np.pi * (narrow + wide))
    use_interval = reflection_end > tangent
    left = np.where(use_interval, np.maximum(-1, 2 * tangent - reflection_end), tangent)
    right = np.where(use_interval, reflection_end, tangent)
    mean = integral(lambda point: concentration * np.exp(concentration * (point - 1)), left, right)
    return (
        mean / np.maximum(right - left, 1e-100)
        + np.where(use_interval, 0, concentration * np.exp(concentration * (tangent - 1)))
    )


def symmetric_vector(matrix):
    """Represent trace pairing against the entries (g00, g11, g01)."""
    return matrix[[0, 1, 0], [0, 1, 1]] * np.array([1, 1, 2])


def symmetric_matrix(entries):
    return np.array([[entries[0], entries[2]], [entries[2], entries[1]]])


LABEL_FORMS = np.array([symmetric_vector(np.outer(vector, vector)) for vector in LABEL_VECTORS])


def positive_matrix_power(matrix, exponent):
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    return (eigenvectors * (np.maximum(eigenvalues, 1e-30)**exponent)) @ eigenvectors.T


def gram_support(first_caps):
    """Outer support vertices for (ST26) and the all-caps-active tangent points."""
    angles = np.arange(48) * np.pi / 48
    directions = np.stack((np.cos(angles), np.sin(angles)), axis=1)
    psd_forms = -np.array([symmetric_vector(np.outer(vector, vector)) for vector in directions])
    inequalities = np.concatenate((LABEL_FORMS, psd_forms))
    caps_squared = first_caps**2
    tangent_points = [symmetric_matrix(np.linalg.solve(LABEL_FORMS, square)) for square in caps_squared]
    assert np.min(np.linalg.eigvalsh(tangent_points)) > 0
    vertices = []
    for square in caps_squared:
        halfspaces = np.column_stack((inequalities, np.r_[-square, np.zeros(len(directions))]))
        interior = np.array([1, 1, 0]) * min(square) / 2
        vertices.append(HalfspaceIntersection(halfspaces, interior).intersections)
    return vertices, tangent_points


def gram_tangent(source, target, weights, tangent_points):
    """Fix the ST27 tangent minimizing its cost at the two tangent points."""
    head = np.einsum("i,ij,ik->jk", weights, LABEL_VECTORS, LABEL_VECTORS)
    root_target = positive_matrix_power(tangent_points[target], 0.5)
    inverse_root = positive_matrix_power(tangent_points[target], -0.5)
    middle = root_target @ head @ tangent_points[source] @ head @ root_target
    tangent = inverse_root @ positive_matrix_power(middle, 0.5) @ inverse_root
    return symmetric_vector(head @ np.linalg.solve(tangent, head)) / 2, symmetric_vector(tangent) / 2


def fixture_sample():
    fixture = json.loads(FIXTURE.read_text())
    survival = np.array([float(Fraction(value)) for value in fixture["survival"]])
    widths = np.array([float(Fraction(value)) for value in fixture["single_label_mass"]])
    indices = np.array(ANNULI)
    first_width = widths[indices]
    assert np.all(np.diff(first_width) > 0)
    mean_spectator = (1 - first_width) / 2
    variation = ASYMMETRY * (first_width - 1 / 3)
    widths = np.stack((first_width, mean_spectator + variation, mean_spectator - variation), axis=1)
    assert np.all(widths > .001) and np.all(widths < .5)
    radial_coordinates = -np.log((survival[indices] + survival[indices + 1]) / 2)
    masses = survival[indices] - survival[indices + 1]
    return widths, radial_coordinates, masses


def pair_concentration(first, second):
    return 2 * RATE * np.sqrt(first * second) / RADIAL_SCALE


def allocation_strategies(widths, radial_coordinates, masses, angles, first_caps, tangent_points):
    base_prefixes = np.array([
        [prefix_integral(angle_weight, width, angles) for width in row]
        for row in widths
    ])
    strategies = []
    groups = {}

    def add(source, target, kind, capacities, constant, head=None, prefixes=()):
        head_cost = np.zeros_like(widths)
        if head is not None:
            head_cost[source], head_cost[target] = gram_tangent(source, target, head, tangent_points)
            constant += head @ (first_caps[source] * first_caps[target])
        # Normalize the signed costs to the coefficient of a self cosine loss.
        prefix_costs = [
            (row, label, prefix / (2 * base_prefixes[row, label]))
            for row, label, prefix in prefixes
        ]
        groups.setdefault((source, target), []).append(len(strategies))
        strategies.append(Strategy(source, target, kind, capacities, constant, head_cost, head, prefix_costs))

    label_weights = np.eye(3)
    for source in range(len(widths)):
        for target in range(source + 1):
            concentration = pair_concentration(radial_coordinates[source], radial_coordinates[target])
            radial_weight = (
                OBJECTIVE_SCALE * masses[source] * masses[target]
                * np.exp(-RATE**2 * (radial_coordinates[source] + radial_coordinates[target]) / RADIAL_SCALE + concentration)
                * (1 + (source != target)) / RADIAL_SCALE
            )
            for label, capacities in enumerate(label_weights):
                first, second = widths[source, label], widths[target, label]
                source_reserve = -radial_weight * reserve_prefix(concentration, first, angles)
                if source == target:
                    add(source, target, "reserve", capacities, 0,
                        prefixes=[(source, label, 2 * source_reserve)])
                    continue
                narrow, wide = sorted((first, second))
                gap = min(narrow, 1 - wide)
                debit = (wide - narrow)**2 * (1 + np.exp(concentration * (np.cos(2 * np.pi * gap) - 1))) / 4
                target_reserve = -radial_weight * reserve_prefix(concentration, second, angles)
                add(source, target, "reserve", capacities, -radial_weight * debit,
                    prefixes=[(source, label, source_reserve), (target, label, target_reserve)])
            if source == target:
                continue
            cheap = weak_coefficients(concentration, widths[source], widths[target])
            add(source, target, "weak", np.ones(3), 0, head=radial_weight * cheap)
            growing_shifts = (widths[target, 1:] - widths[source, 1:]) / 2
            if concentration > 35 or min(growing_shifts) <= 1e-8:
                continue
            shift_sum = sum(growing_shifts)
            capped = np.minimum(shift_sum, widths[source])
            baseline = np.dot([-1, 1, 1], shift_sum * capped - capped**2 / 2) / (2 * shift_sum)
            atoms = capped[:, None]**2 * (angles >= shift_sum) / (2 * shift_sum)
            shape = [
                transport_coefficients(concentration, widths[source, label], widths[target, label], angles)
                for label in (1, 2)
            ]
            for first, second in TRANSPORT_SHARES:
                shares = np.array([first, second])
                first_modes, anchors, demands = map(np.array, zip(*shape, strict=True))
                joint_anchor = 2 * min(shares * anchors * growing_shifts)
                signed_prefix = radial_weight * joint_anchor * atoms * np.array([1, -1, -1])[:, None]
                signed_prefix[1:] += radial_weight * shares[:, None] * demands
                add(source, target, f"transport {first:g}/{second:g}", np.r_[0, shares],
                    radial_weight * joint_anchor * baseline,
                    head=radial_weight * np.r_[0, shares * first_modes],
                    prefixes=[(source, label, values) for label, values in enumerate(signed_prefix)])
    return strategies, groups


def allocation_problem(strategies, groups, vertices, first_caps, angle_count):
    n = len(vertices)
    strategy_count = len(strategies)
    prefix_start = 3 * len(groups)
    gram_start = prefix_start + n * 3 * angle_count
    gram_indices = list(accumulate((len(row) for row in vertices), initial=gram_start))
    gamma_start = strategy_count
    row_bound_start = gamma_start + n * 3

    constraints = lil_matrix((gram_indices[-1], strategy_count + n * 4))
    upper_bounds = np.zeros(gram_indices[-1])
    objective = np.zeros(strategy_count + n * 4)
    objective[gamma_start:row_bound_start] = first_caps.flatten()**2
    objective[row_bound_start:] = 1
    pair_indices = {pair: 3 * index for index, pair in enumerate(groups)}

    def prefix_row(row, label):
        start = prefix_start + (3 * row + label) * angle_count
        return slice(start, start + angle_count)

    for index, strategy in enumerate(strategies):
        pair = pair_indices[(strategy.source, strategy.target)]
        constraints[pair:pair + 3, index] = strategy.capacities[:, None]
        upper_bounds[pair:pair + 3] = 1
        objective[index] = -strategy.constant
        for row, label, values in strategy.prefix_cost:
            constraints[prefix_row(row, label), index] = values[:, None]
        for row, support in enumerate(vertices):
            rows = slice(gram_indices[row], gram_indices[row + 1])
            constraints[rows, index] = (support @ strategy.head_cost[row])[:, None]
    for row, support in enumerate(vertices):
        gamma = gamma_start + 3 * row
        for label in range(3):
            constraints[prefix_row(row, label), gamma + label] = -1
        rows = slice(gram_indices[row], gram_indices[row + 1])
        constraints[rows, gamma:gamma + 3] = -(support @ LABEL_FORMS.T)
        constraints[rows, row_bound_start + row] = -1
    variable_bounds = [(0, 1)] * strategy_count + [(0, None)] * (3 * n) + [(None, None)] * n
    return objective, constraints.tocsr(), upper_bounds, variable_bounds


def compare(widths, radial_coordinates, strategies, groups, problem):
    objective, constraints, upper_bounds, variable_bounds = problem

    def solve(label, bounds):
        result = linprog(objective, A_ub=constraints, b_ub=upper_bounds,
                         bounds=bounds, method="highs", options={
                             "dual_feasibility_tolerance": 1e-8,
                             "primal_feasibility_tolerance": 1e-8,
                         })
        if not result.success:
            raise RuntimeError(f"{label} failed: {result.message}")
        print(f"{label:30s} sampled reserve {-result.fun / OBJECTIVE_SCALE:.12g}")
        return result

    joint = solve("joint", variable_bounds.copy())
    for name, threshold in (("strict", .022), ("inclusive", .012)):
        bounds = variable_bounds.copy()
        for (source, target), indices in groups.items():
            settings = np.zeros(len(indices))
            shift = min((widths[target, 1:] - widths[source, 1:]) / 2)
            concentration = pair_concentration(radial_coordinates[source], radial_coordinates[target])
            if source == target:
                settings[:3] = 1
            elif shift > threshold and concentration < 32 and len(indices) > 4:
                settings[0] = 1
                settings[4] = 1
            elif max(abs(widths[source] - widths[target])) < .017:
                settings[:3] = 1
            else:
                settings[3] = 1
            for index, setting in zip(indices, settings, strict=True):
                bounds[index] = (setting, setting)
        solve(f"{name} fixed greedy", bounds)

    for name, threshold in (("no transport", 10), ("strict transport", .022), ("inclusive transport", .012)):
        bounds = variable_bounds.copy()
        for (source, target), indices in groups.items():
            shift = min((widths[target, 1:] - widths[source, 1:]) / 2)
            concentration = pair_concentration(radial_coordinates[source], radial_coordinates[target])
            if shift < threshold or concentration >= 32:
                for index in indices[4:]:
                    bounds[index] = (0, 0)
        solve(f"{name} with LP allocation", bounds)

    for pair in ((77, 76), (79, 78)):
        source, target = map(ANNULI.index, pair)
        used = [
            (strategies[index].kind, round(joint.x[index], 5))
            for index in groups[(source, target)]
            if joint.x[index] > 1e-5
        ]
        print(f"joint allocation on fixture pair {pair} {used}")


def shared_head(strategies, caps, problem, prefix_count):
    """Fit the shared PSD dual with numerical directional cuts."""
    n = len(caps)
    count = len(strategies)
    operators = np.zeros((count + 6*n, 2*n, 2*n))
    for j, st in enumerate(strategies):
        if st.head_weight is None:
            continue
        i = slice(2*st.source, 2*st.source+2)
        k = slice(2*st.target, 2*st.target+2)
        block = np.einsum("i,ij,ik->jk", st.head_weight, LABEL_VECTORS, LABEL_VECTORS) / 2
        operators[j, i, k] -= block
        operators[j, k, i] -= block
    for j in range(6*n):
        row, label = divmod(j % (3*n), 3)
        idx = slice(2*row, 2*row+2)
        operators[count+j,idx,idx] = np.outer(LABEL_VECTORS[label], LABEL_VECTORS[label])
    obj, cons, ub, bounds = problem
    base = cons[:prefix_count,:count+3*n]
    base = hstack([base, csr_matrix((prefix_count, 3*n))]).tocsr()
    obj = np.r_[obj[:count+3*n], caps.flatten()**2]
    bounds = [(0, 1)]*count + [(0,None)]*(6*n)
    rows = []
    best = np.inf
    tolerance = OBJECTIVE_SCALE * 1e-9
    for it in range(650):
        matrix = vstack((base, csr_matrix(np.array(rows)))) if rows else base
        result = linprog(obj, A_ub=matrix, b_ub=np.r_[ub[:prefix_count], np.zeros(len(rows))],
                         bounds=bounds, method="highs", options={
                             "dual_feasibility_tolerance": 1e-8,
                             "primal_feasibility_tolerance": 1e-8})
        assert result.success, result.message
        spectral, vectors = np.linalg.eigh(np.einsum("i,ijk->jk", result.x, operators))
        lower = result.fun
        upper = lower + max(0, -min(spectral)) * np.sum(caps**2)
        best = min(best, upper)
        if it % 50 == 0 or it == 649 or best - lower < tolerance:
            print("shared",it,len(rows),float(-best/OBJECTIVE_SCALE),float(-lower/OBJECTIVE_SCALE),
                  "min eigen",min(spectral),flush=True)
        if best - lower < tolerance:
            break
        for direction in vectors[:,spectral < -1e-10].T:
            rows.append(-np.einsum("j,ijk,k->i", direction, operators, direction))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--shared-head", action="store_true", help="Also fit a shared directional PSD dual.")
    args = parser.parse_args()
    widths, radial_coordinates, masses = fixture_sample()
    first_caps = np.sin(np.pi * widths) / np.pi
    vertices, tangent_points = gram_support(first_caps)
    atoms = np.array([
        (widths[source, 0] - widths[target, 0]) / 2
        for source in range(len(widths)) for target in range(source)
    ])
    angles = np.unique(np.r_[
        .5 * (np.arange(1, 151) / 150)**1.5, atoms, np.maximum(atoms - 1e-7, 1e-8)
    ])
    strategies, groups = allocation_strategies(widths, radial_coordinates, masses, angles, first_caps, tangent_points)
    problem = allocation_problem(strategies, groups, vertices, first_caps, len(angles))
    print(f"annuli {ANNULI}, asymmetry {ASYMMETRY}, sampled angles {len(angles)}")
    print(f"constraint rows {problem[1].shape[0]}, variables {problem[1].shape[1]}")
    compare(widths, radial_coordinates, strategies, groups, problem)
    if args.shared_head:
        prefix_count = 3 * len(groups) + 3 * len(first_caps) * len(angles)
        shared_head(strategies, first_caps, problem, prefix_count)


if __name__ == "__main__":
    main()
