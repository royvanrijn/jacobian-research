#!/usr/bin/env python3
"""Replay the adaptive-prime terminal-15 tropical Sylvester experiment."""

import argparse
import json
from pathlib import Path
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import comb, log
from random import Random


@lru_cache(maxsize=None)
def factor(value):
    factors = []
    divisor = 2
    while divisor * divisor <= value:
        if value % divisor:
            divisor = 3 if divisor == 2 else divisor + 2
            continue
        multiplicity = 0
        while value % divisor == 0:
            value //= divisor
            multiplicity += 1
        factors.append((divisor, multiplicity))
    if value > 1:
        factors.append((value, 1))
    return tuple(factors)


def coefficient_factors(rows, order):
    """Factor coefficients of Q_order(z)/Q_order(0) by signed factorial ramps."""
    coefficients = [Counter(dict(factor(comb(order, k)))) for k in range(order + 1)]
    for (a, b), multiplicity in rows.items():
        direction = 1 if b > a else -1
        current = Counter()
        for k in range(1, order + 1):
            old = order * a + (k - 1) * (b - a)
            new = old + b - a
            for value in range(min(old, new) + 1, max(old, new) + 1):
                for prime, exponent in factor(value):
                    current[prime] += direction * exponent * multiplicity
            coefficients[k].update(current)
    return coefficients


def prime_inputs(rows, n):
    factors = [coefficient_factors(rows, j) for j in (n, n + 1)]
    support = sorted({p for block in factors for c in block for p in c if c[p]})
    for p in support:
        yield p, tuple(tuple(c[p] for c in block) for block in factors), factors


def polygon(ordinates):
    """Return left and right endpoints for each lower Newton slope."""
    vertices = []
    for k, v in enumerate(ordinates):
        while len(vertices) > 1:
            i, j = vertices[-2:]
            if (ordinates[j] - ordinates[i]) * (k - j) < (v - ordinates[j]) * (j - i):
                break
            vertices.pop()
        vertices.append(k)
    return {
        Fraction(ordinates[j] - ordinates[i], j - i): (i, j)
        for i, j in zip(vertices, vertices[1:])
    }


def newton_widths(edges, shared):
    lower, upper = edges
    return [
        (s.denominator, min(lower[s][1] - lower[s][0], upper[s][1] - upper[s][0]))
        for s in sorted(shared)
    ]


def permits_even_degree(widths):
    degrees = {0}
    for denominator, width in widths:
        degrees = {degree + w for degree in degrees for w in range(0, width + 1, denominator)}
    return any(degree > 0 and degree % 2 == 0 for degree in degrees)


def sylvester(arrays):
    """Rows are shifts of the two arrays, in ascending coefficient order."""
    lower, upper = map(tuple, arrays)
    n, terminal = len(lower) - 1, len(upper) - 1
    return tuple(
        (None,) * shift + coefficients + (None,) * (count - shift - 1)
        for coefficients, count in ((lower, terminal), (upper, n))
        for shift in range(count)
    )


def hungarian(matrix):
    """Return an exact optimal assignment and dual potentials or None."""
    size = len(matrix)
    row_dual, col_dual = [0] * (size + 1), [0] * (size + 1)
    assignment, previous = [0] * (size + 1), [0] * (size + 1)
    for row in range(1, size + 1):
        assignment[0] = row
        column = 0
        distances = [float("inf")] * (size + 1)
        used = [False] * (size + 1)
        while True:
            used[column] = True
            active_row = assignment[column]
            delta, next_column = float("inf"), 0
            for other in range(1, size + 1):
                if used[other]:
                    continue
                weight = matrix[active_row - 1][other - 1]
                if weight is not None:
                    reduced = weight - row_dual[active_row] - col_dual[other]
                    if reduced < distances[other]:
                        distances[other] = reduced
                        previous[other] = column
                if distances[other] < delta:
                    delta, next_column = distances[other], other
            if not next_column:
                return None
            for other in range(size + 1):
                if used[other]:
                    row_dual[assignment[other]] += delta
                    col_dual[other] -= delta
                else:
                    distances[other] -= delta
            column = next_column
            if not assignment[column]:
                break
        while column:
            step = previous[column]
            assignment[column] = assignment[step]
            column = step
    matching = [0] * size
    for column, row in enumerate(assignment[1:]):
        matching[row - 1] = column
    return matching, row_dual[1:], col_dual[1:]


def acyclic(tight_columns, matching, rows):
    """Test the directed graph obtained by contracting the matched edges."""
    unseen = rows
    visiting = 0

    def visit(row):
        nonlocal unseen, visiting
        bit = 1 << row
        unseen ^= bit
        visiting |= bit
        neighbors = tight_columns[matching[row]] & rows & ~bit
        while neighbors:
            next_bit = neighbors & -neighbors
            neighbors ^= next_bit
            if visiting & next_bit:
                return False
            if unseen & next_bit and not visit(next_bit.bit_length() - 1):
                return False
        visiting ^= bit
        return True

    while unseen:
        if not visit((unseen & -unseen).bit_length() - 1):
            return False
    return True


def tropically_nonsingular_minor(matrix):
    """Find a unique minimum in some one-row, one-column deletion."""
    size = len(matrix)
    assert size > 1
    if (solution := hungarian(matrix)) is None:
        # All Sylvester matrices in this experiment have a full matching.
        raise ValueError("matrix needs a full matching")
    matching, u, v = solution
    # Label columns by their matched row. Arc i -> j uses row i and
    # the column previously assigned to row j.
    incoming = [[] for _ in range(size)]
    for i, row in enumerate(matrix):
        for j, column in enumerate(matching):
            if (weight := row[column]) is not None:
                reduced = weight - u[i] - v[column]
                assert reduced >= 0
                incoming[j].append((i, reduced))

    for deleted_row in range(size):
        # Distances to the deleted row. Choose paths with a strictly
        # decreasing settlement index, even along zero-weight arcs.
        dist = [float("inf")] * size
        successor = [None] * size
        dist[deleted_row] = 0
        pending = set(range(size))
        while pending:
            j = min(pending, key=dist.__getitem__)
            if dist[j] == float("inf"):
                break
            pending.remove(j)
            for i, weight in incoming[j]:
                if i in pending and dist[j] + weight < dist[i]:
                    dist[i] = dist[j] + weight
                    successor[i] = j
        # A finite common value on unreachable rows is a feasible
        # potential since no arc goes from unreachable to reachable.
        finite_ceiling = max(d for d in dist if d < float("inf"))
        tight_columns = [0] * size
        for j, arcs in enumerate(incoming):
            dj = finite_ceiling if j in pending else dist[j]
            for i, weight in arcs:
                di = finite_ceiling if i in pending else dist[i]
                if weight + dj == di:
                    tight_columns[j] |= 1 << i

        active_rows = ((1 << size) - 1) ^ (1 << deleted_row)
        for start in range(size):
            if start in pending:
                continue
            minor_matching = list(range(size))
            current = start
            while current != deleted_row:
                following = successor[current]
                minor_matching[current] = following
                current = following
            if acyclic(tight_columns, minor_matching, active_rows):
                entries = tuple((i, matching[minor_matching[i]]) for i in range(size) if i != deleted_row)
                return deleted_row, matching[start], entries
    return None


def brute_minor(matrix):
    size = len(matrix)
    for delete_row in range(size):
        rows = [i for i in range(size) if i != delete_row]
        for delete_col in range(size):
            costs = []
            for cols in permutations(j for j in range(size) if j != delete_col):
                values = [matrix[i][j] for i, j in zip(rows, cols)]
                if None not in values:
                    costs.append(sum(values))
            if costs and costs.count(min(costs)) == 1:
                return True
    return False


def verify_witness(matrix, witness):
    """Independently verify one optimal matching by banning its edges."""
    dropped_row, dropped_column, entries = witness
    size = len(matrix)
    rows = [i for i in range(size) if i != dropped_row]
    cols = [i for i in range(size) if i != dropped_column]
    assert [i for i, _ in entries] == rows
    assert sorted(j for _, j in entries) == cols
    weight = sum(matrix[i][j] for i, j in entries)
    submatrix = [[matrix[i][j] for j in cols] for i in rows]
    local_columns = {column: index for index, column in enumerate(cols)}
    for index, (_, column) in enumerate(entries):
        local = local_columns[column]
        value = submatrix[index][local]
        submatrix[index][local] = None
        solution = hungarian(submatrix)
        submatrix[index][local] = value
        if solution is not None:
            matching = solution[0]
            assert sum(submatrix[row][col] for row, col in enumerate(matching)) > weight
    return weight


def check_small_cases():
    rng = Random(15014)
    for size in range(2, 6):
        for _ in range(35):
            matrix = [
                [rng.randrange(-2, 3) if i == j or rng.randrange(3) else None for j in range(size)]
                for i in range(size)
            ]
            witness = tropically_nonsingular_minor(matrix)
            assert bool(witness) == brute_minor(matrix)
            if witness is not None:
                verify_witness(matrix, witness)
    assert tropically_nonsingular_minor(sylvester(((0,) * 15, (0,) * 16))) is None


def factorial_valuation(number, prime):
    result = 0
    while number:
        number //= prime
        result += number
    return result


def direct_valuations(rows, prime, orders):
    """Check normalized ramp valuations against Legendre's formula."""
    return tuple(
        tuple(
            factorial_valuation(order, prime)
            - factorial_valuation(k, prime)
            - factorial_valuation(order - k, prime)
            + sum(
                multiplicity * (
                    factorial_valuation((order - k) * a + k * b, prime)
                    - factorial_valuation(order * a, prime)
                )
                for (a, b), multiplicity in rows.items()
            )
            for k in range(order + 1)
        )
        for order in orders
    )


def gcd_degree(first, second, prime):
    a, b = list(first), list(second)
    while b:
        inverse = pow(b[-1], -1, prime)
        while len(a) >= len(b):
            shift = len(a) - len(b)
            scale = a[-1] * inverse % prime
            for i, value in enumerate(b):
                a[shift + i] = (a[shift + i] - scale * value) % prime
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    return len(a) - 1


def edge_support(ordinates, slope, left, right):
    return [k for k in range(left, right + 1) if ordinates[k] - ordinates[left] == slope * (k - left)]


def residual_widths(profile, factors, edges, shared, prime):
    widths = []
    for slope in sorted(shared):
        forms = []
        for valuations, factor_block, polygon_edges in zip(profile, factors, edges):
            left, right = polygon_edges[slope]
            form = [0] * (right - left + 1)
            for k in edge_support(valuations, slope, left, right):
                residue = 1
                for other, exponent in factor_block[k].items():
                    if other != prime and exponent:
                        residue = residue * pow(other, exponent, prime) % prime
                form[k - left] = residue
            forms.append(form)
        degree = gcd_degree(*forms, prime)
        denominator = slope.denominator
        widths.append((denominator, degree - degree % denominator))
    return widths


SCALE = 10**6
ORDERS = (14, 15)
BANDS = ((1/32, 1/8), (1/8, 1/2), (1/2, 2), (2, 8))
MULTIPLICITIES = (16, 64, 256, 1024)
PERTURBATIONS = ((0, 0), (-1, 1), (1, -1))
CONTROL = (((5, 9), (9, 5), (2, 3), (2, 9), (9, 1)), 19)
RECEIPT = Path(__file__).with_name("multivariate_tropical_sylvester_verification.json")


def core_data(core, order, np):
    logs = np.array([log(comb(order, k)) for k in range(order + 1)])
    endpoint_log = 0.0
    for a, b in core:
        low, high = sorted((a, b))
        gap = high - low
        row = np.array([
            sum(log(order * low + value) for value in range(1, gap * k + 1))
            for k in range(order + 1)
        ])
        center = row[-1] / order
        row -= center * np.arange(order + 1)
        logs += row if a < b else row[::-1]
        endpoint_log += center if a < b else -center
    weights = np.array([k * (order - k) / (2 * order) for k in range(order + 1)])
    return logs, endpoint_log, weights


def approximate_reference_distance(data, tau, np):
    roots = []
    for logs, _, weights in data:
        all_roots = np.roots(np.exp(logs - tau * weights)[::-1])
        upper = all_roots[all_roots.imag > 0]
        if len(upper) != 7:
            raise ValueError("unexpected number of upper-half-plane roots in numerical ranking")
        roots.append(np.log(upper))
    delta = roots[1][np.newaxis, :] - roots[0][:, np.newaxis]
    center = data[1][1] - data[0][1]
    step = log(15 / 14)
    drift = np.rint((delta.real - center) / step).astype(int)
    # Retain a margin inside the physical cone for the two tail-height groups.
    bias = np.clip(420 * (center + drift * step - delta.real), -0.9 * tau, 0.9 * tau)
    error = abs(delta - (center + drift * step - bias / 420))
    index = np.unravel_index(error.argmin(), error.shape)
    return float(error[index]), int(drift[index]), float(bias[index])


def discover_targets():
    """Numerical ranking only. The exact replay reads the frozen targets."""
    import numpy as np

    rng = Random(17015)
    pool = [(a, b) for b in range(1, 13) for a in range(b)]
    cores = {((a, b),) for a, b in pool}
    opposed = ((2, 5), (7, 3))
    cores.add(opposed)
    cores.update(((a, b), (b, a)) for a, b in pool)
    for _ in range(700):
        rows = [row if rng.randrange(2) else row[::-1] for row in rng.choices(pool, k=rng.choice([2, 2, 2, 3, 3, 4]))]
        core = tuple(sorted(rows))
        cores.add(min(core, tuple(sorted(row[::-1] for row in rows))))

    def pack(core, tau, drift, bias, error):
        return {
            "core": [list(row) for row in core],
            "tau_micro": round(tau * SCALE),
            "lambda_micro": round(bias * SCALE),
            "h": drift,
            "approximate_reference_distance": round(error, 10),
        }

    targets = []
    counts = []
    for low, high in BANDS:
        ranked = []
        for core in sorted(cores):
            strength = sum(Fraction((a - b) ** 2, max(a, b)) for a, b in core)
            limit = min(high, float(12 - strength))
            if limit < low or max(Fraction(abs(a - b), max(a, b)) for a, b in core) < Fraction(1, 8):
                continue
            data = [core_data(core, order, np) for order in ORDERS]
            best, tau = min((approximate_reference_distance(data, x, np), x) for x in np.linspace(low, limit, 33))
            step = (limit - low) / 32
            for _ in range(3):
                grid = np.linspace(max(low, tau - step), min(limit, tau + step), 13)
                best, tau = min((approximate_reference_distance(data, x, np), x) for x in grid)
                step /= 6
            error, drift, bias = best
            ranked.append((error, core, tau, drift, bias))
        counts.append(len(ranked))
        targets.extend(pack(core, tau, drift, bias, error) for error, core, tau, drift, bias in sorted(ranked)[:6])
    data = [core_data(opposed, order, np) for order in ORDERS]
    for tau in (1/8, 1/2, 2):
        error, drift, bias = approximate_reference_distance(data, tau, np)
        targets.append(pack(opposed, tau, drift, bias, error))
    return counts, targets


def tail_rows(target, multiplicity, offset):
    h = target["h"]
    tau = target["tau_micro"]
    bias = target["lambda_micro"]
    assert abs(bias) < tau
    positive, negative = multiplicity + max(h, 0), multiplicity + max(-h, 0)
    hi_pos = round(Fraction(2 * SCALE * positive, tau + bias)) + offset[0]
    hi_neg = round(Fraction(2 * SCALE * negative, tau - bias)) + offset[1]
    assert hi_pos > 1 and hi_neg > 1
    return Counter({(hi_pos - 1, hi_pos): positive, (hi_neg, hi_neg - 1): negative})


def ordinary_distance_range(targets):
    """Numerical distances of actual profiles, in the same log-root metric."""
    import numpy as np

    scores = []
    for target in targets:
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                rows = Counter(map(tuple, target["core"])) + tail_rows(target, multiplicity, offset)
                roots = []
                for order in ORDERS:
                    log_binomials = np.array([log(comb(order, k)) for k in range(order + 1)])
                    log_coefficients = log_binomials.copy()
                    center = 0.0
                    for row, count in rows.items():
                        logs, shift, _ = core_data((row,), order, np)
                        log_coefficients += count * (logs - log_binomials)
                        center += count * shift
                    zeros = np.roots(np.exp(log_coefficients)[::-1])
                    roots.append(np.log(zeros[zeros.imag >= 0]) - center)
                scores.append(float(abs(roots[1][np.newaxis, :] - roots[0][:, np.newaxis]).min()))
    return min(scores), max(scores)


def witness_data(arrays, matching):
    row, column, entries = matching
    return {
        "deleted_row": row,
        "deleted_column": column,
        "matching_columns": [j for _, j in entries],
        "minimum_weight": verify_witness(sylvester(arrays), matching),
    }


def evaluate(targets):
    prime_counts = Counter()
    profile_counts = Counter()
    diffuse_prime_counts = Counter()
    diffuse_profile_counts = Counter()
    extra = {}
    height_low, height_high = None, 0
    tau_error, bias_error = Fraction(0), Fraction(0)
    first_primes = {name: set() for name in ("newton", "residual", "tropical")}
    for index, target in enumerate(targets):
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                tail = tail_rows(target, multiplicity, offset)
                assert sum((b - a) * m for (a, b), m in tail.items()) == target["h"]
                heights = [max(row) for row in tail]
                height_low = min([height_low, *heights]) if height_low is not None else min(heights)
                height_high = max(height_high, *heights)
                actual_tau = sum(Fraction(m, max(a, b)) for (a, b), m in tail.items())
                actual_bias = sum(Fraction((b - a) * m, max(a, b)) for (a, b), m in tail.items())
                target_tau = Fraction(target["tau_micro"], SCALE)
                target_bias = Fraction(target["lambda_micro"], SCALE)
                tau_difference = abs(actual_tau - target_tau)
                bias_difference = abs(actual_bias - target_bias)
                tau_error = max(tau_error, tau_difference)
                bias_error = max(bias_error, bias_difference)
                diffuse = min(heights) >= 32 and max(tau_difference, bias_difference) <= target_tau / 32
                rows = Counter(map(tuple, target["core"])) + tail
                reported = set()
                for prime, arrays, factors in prime_inputs(rows, ORDERS[0]):
                    assert arrays == direct_valuations(rows, prime, ORDERS)
                    edges = tuple(map(polygon, arrays))
                    shared = edges[0].keys() & edges[1].keys()
                    widths = newton_widths(edges, shared)
                    newton_survives = permits_even_degree(widths)
                    residual = residual_widths(arrays, factors, edges, shared, prime) if newton_survives else widths
                    residual_survives = permits_even_degree(residual)
                    matching = tropically_nonsingular_minor(sylvester(arrays))
                    if len(shared) > 1:
                        assert matching is None
                    if len(shared) == 1:
                        slope = next(iter(shared))
                        supports = [
                            edge_support(values, slope, *edge[slope])
                            for values, edge in zip(arrays, edges)
                        ]
                        if min(map(len, supports)) >= 3:
                            assert matching is None
                    tests = {
                        "newton": not newton_survives,
                        "residual": not residual_survives,
                        "tropical": matching is not None,
                    }
                    prime_counts["tested"] += 1
                    if diffuse:
                        diffuse_prime_counts["tested"] += 1
                    for name, result in tests.items():
                        if result:
                            prime_counts[name] += 1
                            if diffuse:
                                diffuse_prime_counts[name] += 1
                            if name not in reported:
                                first_primes[name].add(prime)
                                reported.add(name)
                    if matching is not None and newton_survives:
                        prime_counts["tropical_beyond_newton"] += 1
                        if diffuse:
                            diffuse_prime_counts["tropical_beyond_newton"] += 1
                        if residual_survives:
                            prime_counts["tropical_beyond_residual"] += 1
                            if diffuse:
                                diffuse_prime_counts["tropical_beyond_residual"] += 1
                        key = f"{index}/{multiplicity}/{offset[0]}/{offset[1]}/{prime}"
                        extra[key] = {
                            "newton_widths_by_denominator": widths,
                            "residual_widths_by_denominator": residual,
                            **witness_data(arrays, matching),
                        }
                    if not newton_survives and matching is None:
                        prime_counts["newton_beyond_tropical"] += 1
                        if diffuse:
                            diffuse_prime_counts["newton_beyond_tropical"] += 1
                profile_counts["tested"] += 1
                if diffuse:
                    diffuse_profile_counts["tested"] += 1
                for name in reported:
                    profile_counts[name] += 1
                    if diffuse:
                        diffuse_profile_counts[name] += 1

    rows, prime = CONTROL
    profile = Counter(rows)
    arrays, factors = next((values, fs) for p, values, fs in prime_inputs(profile, ORDERS[0]) if p == prime)
    edges = tuple(map(polygon, arrays))
    shared = edges[0].keys() & edges[1].keys()
    assert arrays == direct_valuations(profile, prime, ORDERS)
    widths = newton_widths(edges, shared)
    witness = tropically_nonsingular_minor(sylvester(arrays))
    assert widths == [(1, 5)] and witness is not None
    return {
        "orders": list(ORDERS),
        "prime_tests": dict(sorted(prime_counts.items())),
        "profile_tests": dict(sorted(profile_counts.items())),
        "diffuse_subset_prime_tests": dict(sorted(diffuse_prime_counts.items())),
        "diffuse_subset_profile_tests": dict(sorted(diffuse_profile_counts.items())),
        "distinct_first_success_primes": {name: sorted(primes) for name, primes in first_primes.items()},
        "tail_heights": [height_low, height_high],
        "max_tau_error": str(tau_error),
        "max_lambda_error": str(bias_error),
        "tropical_success_beyond_newton": extra,
        "progression": progression_certificate(targets[1]),
        "sparse_face_control": {
            "rows": [list(row) for row in rows],
            "prime": prime,
            "newton_widths_by_denominator": widths,
            "residual_widths_by_denominator": residual_widths(arrays, factors, edges, shared, prime),
            "coefficient_valuations": [list(values) for values in arrays],
            **witness_data(arrays, witness),
        },
    }


def progression_certificate(target):
    """Prove that the p=2 gain persists on an infinite height progression."""
    start = 1024
    offset = (-1, 1)
    prime = 2
    assert target["core"] == [[6, 7]]
    assert (target["tau_micro"], target["lambda_micro"], target["h"]) == (31250, 28125, -1)

    tail = tail_rows(target, start, offset)
    assert tail == Counter({(34491, 34492): 1024, (656001, 656000): 1025})
    ramp = [
        order * min(a, b) + k
        for a, b in tail
        for order in ORDERS
        for k in range(1, order + 1)
    ]
    greatest_valuation = max((value & -value).bit_length() - 1 for value in ramp)
    # Both rounded heights change by integer multiples of 640*2**exponent.
    # This preserves all ramp valuations once that increment is deeper.
    exponent = max(0, greatest_valuation - 6)
    period = 19 * 2**exponent
    assert (period * 640 // 19) % 2**(greatest_valuation + 1) == 0

    rows = Counter(map(tuple, target["core"])) + tail
    base = direct_valuations(rows, prime, ORDERS)
    rate = direct_valuations(Counter({row: 1 for row in tail}), prime, ORDERS)
    binomial = direct_valuations(Counter(), prime, ORDERS)
    rate = tuple(tuple(a - b for a, b in zip(block, binoms)) for block, binoms in zip(rate, binomial))
    later = direct_valuations(Counter(map(tuple, target["core"])) + tail_rows(target, start + period, offset), prime, ORDERS)
    assert later == tuple(tuple(a + period * b for a, b in zip(block, rates)) for block, rates in zip(base, rate))

    slope = Fraction(1, 2)
    for values, rates, (left, right) in zip(base, rate, ((3, 5), (8, 10))):
        assert values[right] - values[left] == slope * (right - left)
        assert rates[right] == rates[left]
        # The two faces stay supported only at the two given indices.
        for k in range(len(values)):
            if k not in (left, right):
                assert values[k] - values[left] > slope * (k - left)
                assert rates[k] >= rates[left]

    matrix = sylvester(base)
    witness = tropically_nonsingular_minor(matrix)
    assert witness is not None
    deleted_row, deleted_column, entries = witness
    rate_matrix = sylvester(rate)
    restricted = [
        [value for j, value in enumerate(row) if j != deleted_column]
        for i, row in enumerate(rate_matrix) if i != deleted_row
    ]
    optimum = hungarian(restricted)
    assert optimum is not None
    chosen_rate = sum(rate_matrix[i][j] for i, j in entries)
    assert chosen_rate == sum(restricted[i][j] for i, j in enumerate(optimum[0]))
    return {
        "start": start,
        "period": period,
        "largest_ramp_valuation_at_start": greatest_valuation,
        "common_slope": str(slope),
        "leading_assignment_weight": chosen_rate,
        **witness_data(base, witness),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true", help="repeat the numerical reference ranking with NumPy")
    parser.add_argument("--record", action="store_true", help="recompute and print new evidence instead of comparing it")
    arguments = parser.parse_args()
    if arguments.discover:
        counts, targets = discover_targets()
    else:
        saved = json.loads(RECEIPT.read_text())
        counts, targets = saved["ranked_cores_by_band"], saved["targets"]
    if arguments.discover and not arguments.record:
        saved = json.loads(RECEIPT.read_text())
        assert counts == saved["ranked_cores_by_band"]
        for actual, expected in zip(targets, saved["targets"], strict=True):
            for key in ("core", "tau_micro", "lambda_micro", "h"):
                assert actual[key] == expected[key], (actual, expected)
            assert abs(actual["approximate_reference_distance"] - expected["approximate_reference_distance"]) < 1e-8
        print("PASS: numerical ranking reproduces the frozen reference probes.")
        low, high = ordinary_distance_range(targets)
        print(f"Numerical ordinary log-root distances: {low:.8g} to {high:.8g}.")
        return

    check_small_cases()
    actual = json.loads(json.dumps({"ranked_cores_by_band": counts, "targets": targets, **evaluate(targets)}))
    if arguments.record:
        print(json.dumps(actual, indent=2))
    else:
        assert actual == saved
        print("PASS: replay matches the terminal-15 adaptive-prime evidence.")
        print(json.dumps({"prime_tests": actual["prime_tests"], "profile_tests": actual["profile_tests"]}))


if __name__ == "__main__":
    main()
