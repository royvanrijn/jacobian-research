"""Shared-head right-contact cones with exact rational PSD directions."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
from unittest.mock import patch

from flint import arb
import numpy as np
from scipy import sparse

import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
from check_three_cell_signed_contact_coupled import Affine, PAIRS, arbq, constant
from check_three_cell_signed_contact_projection import propagated_bounds
from three_cell_signed_contact_projection import _SUPPORT_BITS
import three_cell_signed_contact_shared_head as shared
import three_cell_signed_contact_winner_transport as transport


DEGREE = transport.DEGREE
DIRECTION_UNIT = 1 << 20
INFEASIBLE = {"PrimalInfeasible", "AlmostPrimalInfeasible"}


def assemble(box, setup, rate, interval, *, tighten=True):
    """Only the original four contact rows depend on the target rate."""
    if not exact.BAND[0] <= interval[0] <= rate <= interval[1] <= exact.BAND[1]:
        raise ValueError("The target must be inside the retained right-contact band")
    contracted = exact.contract(box) if tighten else (box, None)
    if contracted is None:
        raise ValueError("Empty contracted head")
    bounded, third = contracted
    # Keep a nonzero normalization radius when contraction fixes a coordinate.
    framing = tuple((lo, hi) if lo < hi else old if old[0] < old[1] else (lo-1, lo+1)
                    for old, (lo, hi) in zip(box, bounded, strict=True))
    pair_weights = []
    pair_rows = transport.pair_rows

    def capture_pairs(problem, *args):
        offset = problem.variables
        result = pair_rows(problem, *args[:-1], transport.RHO)
        pair_weights.extend(tuple(Affine({offset + j*(DEGREE+1) + i: arb(1)})
                                  for i in range(2)) for j in range(len(PAIRS)))
        return result

    try:
        with patch.object(transport, "pair_rows", capture_pairs):
            problem, _, head, _, coordinates, *_ = transport.transported_model(bounded, setup, rate)
    except ValueError as exc:
        if str(exc) != "Empty retained head interval":
            raise
        raise ValueError("Empty contracted head") from exc

    lift = shared.HeadLift(problem, coordinates, framing)
    lift.coordinate_products()
    lift.spectral_rows(head, pair_weights)
    shared.geometry(problem, head, coordinates, lift, include_products=True)

    if not tighten:
        return problem, lift

    # Propagated one-dimensional second-moment constraints are affine
    # functions of the three heads, including the dependent third head.
    quad = head[:, 2:].ravel()
    scale = 3 << _SUPPORT_BITS
    diag = arb(2).sqrt()
    for form, lo, hi in propagated_bounds(bounded[:3]):
        value = sum(quad[j]*(c*(diag if j%3 != 1 else 1)) for j, c in form)
        left = value-constant(Fraction(lo, scale))
        right = constant(Fraction(hi, scale))-value
        problem.positive(left, right)
        lift.bound_products(left)
        lift.bound_products(right)

    limits = exact.weight_bounds(bounded, third)
    if limits is None:
        raise ValueError("Empty contracted head")
    for weight, (lo, hi) in zip(problem.absolute_spectrum[:2], limits, strict=True):
        problem.positive(weight-constant(lo), constant(hi)-weight)

    # This row is valid for all correlations in the original band,
    # including the ends. Its coefficients are frozen even during replay.
    upper = exact.BAND[1]
    first, second = problem.absolute_spectrum[:2]
    problem.positive(first*(2*upper)+second*upper**2-constant(exact.slope_value_floor()))
    return problem, lift


def moment_matrix(lift):
    return [[constant(1), *lift.y],
            *[[y, *row] for y, row in zip(lift.y, lift.gram, strict=True)]]


def direction_row(lift, direction):
    """Return a positive rescaling of the exact rational square."""
    if (len(direction) != lift.n+1 or any(type(x) is not int for x in direction)
            or not any(direction)):
        raise ValueError("Invalid integer PSD direction")
    divisor = 1 << max(abs(x).bit_length() for x in direction)
    v = [Fraction(x, divisor) for x in direction]
    matrix = moment_matrix(lift)
    return sum((matrix[i][j]*(v[i]*v[j]*(2 if i != j else 1))
                for i, j in combinations_with_replacement(range(len(v)), 2)), constant(0))


def add_directions(lift, directions):
    for direction in directions:
        lift.problem.positive(direction_row(lift, direction))


def canonical_direction(entries):
    """Convert a rational direction to an exact primitive integer vector."""
    common = lcm(*(x.denominator for x in entries))
    integers = [int(x*common) for x in entries]
    divisor = gcd(*integers)
    if not divisor:
        raise ValueError("The zero direction has no normalization")
    if next(x for x in integers if x) < 0:
        divisor = -divisor
    return tuple(x//divisor for x in integers)


def transfer_direction(direction, source, target):
    """Move a head direction between the two normalized affine charts."""
    coefficients = [Fraction(direction[0])]
    for k, ((a, b), (c, d)) in enumerate(zip(source, target, strict=True), 1):
        radius_old, radius_new = (b-a)/2, (d-c)/2
        coefficients[0] += direction[k]*((c+d-a-b)/2)/radius_old
        coefficients.append(direction[k]*radius_new/radius_old)
    return canonical_direction(coefficients)


def round_direction(vector):
    return canonical_direction([Fraction(round(x*DIRECTION_UNIT)) for x in vector])


def midpoint_solve(problem, lift=None):
    """Clarabel proposes an incumbent or a ray. No solver decision is trusted."""
    import clarabel

    psd = [] if lift is None else lift.psd_rows()
    n = problem.variables
    rows = [*problem.rows(), *psd]
    offsets = np.zeros(len(rows))
    row_ids, col_ids, entries = [], [], []
    for k, row in enumerate(rows):
        for j, coefficient in row.coefficients.items():
            value = float(coefficient.mid())
            if j < 0:
                offsets[k] = value
            else:
                row_ids.append(k)
                col_ids.append(j)
                entries.append(-value)
    matrix = sparse.csc_matrix((entries, (row_ids, col_ids)), shape=(len(rows), n))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    if psd:
        cones.append(clarabel.PSDTriangleConeT(lift.n+1))
    settings = clarabel.DefaultSettings()
    settings.verbose, settings.max_threads, settings.time_limit = False, 1, 25.
    settings.max_iter = 250
    return clarabel.DefaultSolver(sparse.csc_matrix((n, n)), np.zeros(n), matrix,
                                  offsets, cones, settings).solve()


def rational_ray(problem, coefficients):
    ray = list(coefficients)
    i = len(problem.equalities)
    j = i+len(problem.inequalities)
    ray[i:j] = map(lambda value: max(0, value), ray[i:j])
    for cone in problem.socs:
        square = sum(value*value for value in ray[j+1:j+len(cone)])
        root = isqrt(square)
        ray[j] = max(ray[j], root+(root*root<square))
        j += len(cone)
    return ray


def integer_ray(problem, solution):
    """Project the numerical dual proposal into exact orthant and Lorentz cones."""
    scale = max(map(abs, solution.z))
    if not scale:
        return None
    return rational_ray(problem, [round(x/scale*signed.UNIT) for x in solution.z])


def numeric_matrix(lift, values):
    return np.array([[sum(float(v.mid())*(1 if i < 0 else values[i])
                          for i, v in entry.coefficients.items()) for entry in row]
                     for row in moment_matrix(lift)])


def dual_directions(problem, lift):
    """Use a numerical PSD solve only to suggest directions for the SOCP."""
    result = midpoint_solve(problem, lift)
    if str(result.status) not in INFEASIBLE:
        return []
    entries = iter(result.z[len(problem.rows()):])
    matrix = np.zeros((lift.n+1, lift.n+1))
    for j in range(lift.n+1):
        for i in range(j+1):
            matrix[i, j] = matrix[j, i] = next(entries)/(2**.5 if i != j else 1)
    eigenvalues, vectors = np.linalg.eigh(matrix)
    threshold = max(eigenvalues[-1]*1e-8, 1e-14)
    return [round_direction(vector) for eigenvalue, vector in zip(eigenvalues, vectors.T, strict=True)
            if eigenvalue > threshold]


def search(problem, lift, initial=(), iterations=8, dual_seed=True):
    """Refine the cone by rational cuts and return a proposed integer ray."""
    directions = list(dict.fromkeys(map(tuple, initial)))
    add_directions(lift, directions)
    eigens = []
    seeded = False
    result = None
    ray = None
    initial_count = len(directions)
    statuses = []
    for count in range(iterations+1):
        result = midpoint_solve(problem)
        status = str(result.status)
        statuses.append(status)
        if status in INFEASIBLE:
            ray = integer_ray(problem, result)
            break
        if count == iterations:
            break
        new_directions = []
        if status in transport.FEASIBLE:
            matrix = numeric_matrix(lift, result.x)
            eigenvalues, vectors = np.linalg.eigh(matrix)
            eigens.append(float(eigenvalues[0]))
            for eigenvalue, vector in zip(eigenvalues, vectors.T, strict=True):
                if eigenvalue >= -1e-7:
                    break
                direction = round_direction(vector)
                v = np.array(direction, dtype=float)
                if v@matrix@v < -1e-7*(v@v):
                    new_directions.append(direction)
        if dual_seed and not seeded and (count >= 2 or not new_directions):
            new_directions.extend(dual_directions(problem, lift))
            seeded = True
        fresh = [d for d in dict.fromkeys(new_directions) if d not in directions]
        if not fresh:
            break
        directions.extend(fresh)
        add_directions(lift, fresh)
    return dict(status=str(result.status), directions=directions, ray=ray,
                minimum_eigenvalues=eigens, reused_directions=initial_count,
                residuals=[result.r_prim, result.r_dual], solver_statuses=statuses)
