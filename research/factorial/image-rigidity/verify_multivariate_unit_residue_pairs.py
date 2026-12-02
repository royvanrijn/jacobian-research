#!/usr/bin/env python3
"""Replay unit-residue rank certificates for terminal-fifteen probes."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from math import comb, lcm
from pathlib import Path

from verify_multivariate_tropical_sylvester import (
    MULTIPLICITIES,
    ORDERS,
    PERTURBATIONS,
    RECEIPT as PROBE_RECEIPT,
    coefficient_factors,
    direct_valuations,
    hungarian,
    newton_widths,
    permits_even_degree,
    polygon,
    prime_inputs,
    residual_widths,
    sylvester,
    tail_rows,
)
from verify_multivariate_valued_root_pairs import lift_witness

RECEIPT = Path(__file__).with_name("multivariate_unit_residue_pairs_verification.json")
DIGITS = 8


def valuation(value, prime):
    assert value
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def unit(value, prime):
    return value // prime ** valuation(value, prime)


def unit_arrays(factors, prime, modulus):
    arrays = []
    for block in factors:
        residues = []
        for coefficient in block:
            value = 1
            for other_prime, exponent in coefficient.items():
                if other_prime != prime:
                    value = value * pow(other_prime, exponent, modulus) % modulus
            residues.append(value)
        arrays.append(tuple(residues))
    return tuple(arrays)


def direct_unit_arrays(rows, prime, modulus):
    """Check the units without first building the prime factor ledger."""
    arrays = []
    for order in ORDERS:
        values = [unit(comb(order, k), prime) % modulus for k in range(order + 1)]
        for (a, b), multiplicity in rows.items():
            coefficient = 1
            direction = 1 if b >= a else -1
            for k in range(1, order + 1):
                old = (order - k + 1) * a + (k - 1) * b
                new = (order - k) * a + k * b
                for ramp in range(min(old, new) + 1, max(old, new) + 1):
                    coefficient = coefficient * unit(ramp, prime) % modulus
                values[k] = values[k] * pow(coefficient, multiplicity * direction, modulus) % modulus
        arrays.append(tuple(values))
    return tuple(arrays)


def smith_full_row_rank(matrix, prime, digits):
    """Find a maximal square submatrix with all Smith exponents below digits."""
    modulus = prime ** digits
    matrix = [[value % modulus for value in row] for row in matrix]
    row_count, column_count = len(matrix), len(matrix[0])
    columns = list(range(column_count))
    exponents = []
    for index in range(row_count):
        pivot = min(
            (
                (valuation(matrix[i][j], prime), i, j)
                for i in range(index, row_count)
                for j in range(index, column_count)
                if matrix[i][j]
            ),
            default=None,
        )
        if pivot is None:
            return None
        exponent, pivot_row, pivot_column = pivot
        exponents.append(exponent)
        matrix[index], matrix[pivot_row] = matrix[pivot_row], matrix[index]
        for row in matrix:
            row[index], row[pivot_column] = row[pivot_column], row[index]
        columns[index], columns[pivot_column] = columns[pivot_column], columns[index]
        divisor = prime ** exponent
        inverse = pow(matrix[index][index] // divisor, -1, modulus // divisor)
        for i in range(index + 1, row_count):
            quotient = (matrix[i][index] // divisor) * inverse % (modulus // divisor)
            if quotient:
                for j in range(index + 1, column_count):
                    matrix[i][j] = (matrix[i][j] - quotient * matrix[index][j]) % modulus
    return columns[:row_count], exponents


def distances_to(incoming, target):
    size = len(incoming)
    distances = [float("inf")] * size
    distances[target] = 0
    unsettled = set(range(size))
    while unsettled:
        node = min(unsettled, key=lambda i: (distances[i], i))
        if distances[node] == float("inf"):
            break
        unsettled.remove(node)
        for predecessor, weight in incoming[node]:
            distances[predecessor] = min(
                distances[predecessor], distances[node] + weight
            )
    # No finite edge goes from an unreachable row to a reachable one.
    ceiling = max(value for value in distances if value != float("inf"))
    return [ceiling if i in unsettled else val for i, val in enumerate(distances)]


def reduced_matrices(weights):
    """Integral exponents after the distance normalization for each deletion."""
    matching, row_potential, column_potential = hungarian(weights)
    size = len(weights)
    base = [
        tuple(
            None if value is None else value - row_potential[i] - column_potential[j]
            for j, value in enumerate(row)
        )
        for i, row in enumerate(weights)
    ]
    incoming = [
        [(i, base[i][j]) for i in range(size) if base[i][j] is not None]
        for j in matching
    ]
    for removed_row in range(size):
        distances = distances_to(incoming, removed_row)
        exponent_rows = []
        for i in range(size):
            if i == removed_row:
                continue
            row = []
            for matched_row, j in enumerate(matching):
                value = base[i][j]
                if value is not None:
                    value += distances[matched_row] - distances[i]
                    assert value >= 0
                row.append(value)
            exponent_rows.append(tuple(row))
        yield removed_row, tuple(matching), exponent_rows


def scaled_matrix(exponents, units, prime, digits):
    powers = [prime ** i for i in range(digits)]
    modulus = prime ** digits
    return [
        [
            powers[weight] * residue % modulus if weight is not None and weight < digits else 0
            for weight, residue in zip(weight_row, unit_row)
        ]
        for weight_row, unit_row in zip(exponents, units)
    ]


def bareiss(matrix):
    """Exact determinant of an integral center by fraction-free elimination."""
    matrix = [list(row) for row in matrix]
    sign, previous = 1, 1
    for i in range(len(matrix) - 1):
        pivot_row = next((r for r in range(i, len(matrix)) if matrix[r][i]), None)
        if pivot_row is None:
            return 0
        if pivot_row != i:
            matrix[i], matrix[pivot_row] = matrix[pivot_row], matrix[i]
            sign = -sign
        pivot = matrix[i][i]
        for r in range(i + 1, len(matrix)):
            for c in range(i + 1, len(matrix)):
                numerator = pivot * matrix[r][c] - matrix[r][i] * matrix[i][c]
                matrix[r][c], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    return sign * matrix[-1][-1]


def rank_certificate(charts, unit_matrix, prime, digits):
    for removed_row, matching, exponents in charts:
        units = [
            [row[j] for j in matching]
            for i, row in enumerate(unit_matrix)
            if i != removed_row
        ]
        matrix = scaled_matrix(exponents, units, prime, digits)
        result = smith_full_row_rank(matrix, prime, digits)
        if result is None:
            continue
        selected_columns, smith_exponents = result
        det = bareiss([[row[j] for j in selected_columns] for row in matrix])
        assert det and valuation(det, prime) == sum(smith_exponents)
        unused_column = (set(range(len(matching))) - set(selected_columns)).pop()
        return [removed_row, matching[unused_column], max(smith_exponents), sum(smith_exponents)]
    return None


def progression_certificate(target):
    """A first-digit obstruction over the entire fixed p=7 progression."""
    prime, first = 7, 16
    assert target["core"] == [[0, 2], [2, 6], [3, 0], [9, 10]]
    assert (target["tau_micro"], target["lambda_micro"], target["h"]) == (4233333, -793985, -4)
    tail = tail_rows(target, first, (0, 0))
    assert tail == Counter({(8, 9): 16, (8, 7): 20})
    slopes = (Fraction(500000, 859837), Fraction(1000000, 2513659))
    assert all(value.denominator % 2 for value in slopes)
    max_ramp_value = max(
        valuation(r, prime)
        for a, b in tail
        for order in ORDERS
        for r in range(order * min(a, b) + 1, order * max(a, b) + 1)
    )
    period = (prime - 1) * prime ** (max_ramp_value + 1) * lcm(
        *(value.denominator for value in slopes)
    )
    assert period == 635433081993402
    larger_end_increments = [int(period * value) for value in slopes]
    assert all(value % prime ** (max_ramp_value + 1) == 0 for value in larger_end_increments)
    assert period % (prime - 1) == 0

    rows = Counter(map(tuple, target["core"])) + tail
    weights = direct_valuations(rows, prime, ORDERS)
    rates = direct_valuations(Counter({row: 1 for row in tail}), prime, ORDERS)
    assert rates == ((0,) * 15, tuple(int(k in (6, 13)) for k in range(16)))
    edges = tuple(map(polygon, weights))
    assert all(
        rate[k] == 0
        for polygon_edges, rate in zip(edges, rates)
        for endpoints in polygon_edges.values()
        for k in endpoints
    )
    assert edges[0].keys() & edges[1].keys() == {Fraction(1, 7), Fraction(1, 2)}
    factors = tuple(coefficient_factors(rows, j) for j in ORDERS)
    assert tuple(tuple(c[prime] for c in f) for f in factors) == weights
    units = direct_unit_arrays(rows, prime, prime)
    assert units == unit_arrays(factors, prime, prime)
    assert residual_widths(
        weights, factors, edges, {Fraction(1, 7), Fraction(1, 2)}, prime
    ) == [(7, 0), (2, 2)]
    assert lift_witness(weights, prime) == ["distinct slopes"]

    half_face_digits = []
    for weight, residue, rate in zip(weights, units, rates):
        heights = [2 * value - k for k, value in enumerate(weight)]
        minimum = min(heights)
        digits = [
            [k, h - minimum, residue[k]]
            for k, h in enumerate(heights)
            if h - minimum < 2
        ]
        assert all(rate[k] == 0 for k, _, _ in digits)
        half_face_digits.append(digits)
    assert half_face_digits == [
        [[10, 0, 2], [12, 0, 2], [13, 1, 4]],
        [[9, 0, 5], [10, 1, 1], [11, 0, 5]],
    ]
    # After removing the initial powers of X and dividing the face
    # constants, the first-difference polynomial is 2X^3 - 3X.
    # Its remainder modulo X^2+1 is -5X, a unit at every face root.
    assert (-(4 * pow(2, -1, 7)) - pow(5, -1, 7)) % 7 == 2

    return {
        "target_index": 21,
        "prime": prime,
        "initial_multiplicity": first,
        "period": period,
        "initial_tail_rows": [[*row, count] for row, count in sorted(tail.items())],
        "max_ramp_valuation": max_ramp_value,
        "initial_weights": [list(row) for row in weights],
        "weight_rates": [list(row) for row in rates],
        "half_face_digits": half_face_digits,
    }


def small_control():
    # The companion pair differs from sharing (z-1)(z-5) by 4z.
    # Its first unit digits do not exclude two roots, while depth three
    # detects the perturbation. The same coefficient valuations permit
    # two roots in an unrestricted lift.
    arrays = ((5, -6, 1), (5, 18, -23, 4))
    weights = tuple(tuple(valuation(z, 2) for z in block) for block in arrays)
    assert weights == ((0, 1, 0), (0, 1, 0, 2))
    assert lift_witness(weights, 2) is not None
    charts = tuple(reduced_matrices(sylvester(weights)))
    assert rank_certificate(
        charts, sylvester(tuple(tuple(unit(z, 2) % 2 for z in row) for row in arrays)), 2, 1
    ) is None
    assert rank_certificate(
        charts, sylvester(tuple(tuple(unit(z, 2) % 8 for z in row) for row in arrays)), 2, 3
    ) is not None
    assert smith_full_row_rank([[2, 0], [0, 2]], 2, 1) is None
    assert smith_full_row_rank([[2, 0], [0, 2]], 2, 2) == ([0, 1], [1, 1])


def evaluate():
    data = json.loads(PROBE_RECEIPT.read_text())
    prime_counts = Counter()
    precision_counts = Counter()
    profile_keys = set()
    witnesses = {}
    for index, target in enumerate(data["targets"]):
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                rows = Counter(map(tuple, target["core"])) + tail_rows(target, multiplicity, offset)
                for prime, weights, factors in prime_inputs(rows, ORDERS[0]):
                    prime_counts["tested"] += 1
                    edges = tuple(map(polygon, weights))
                    shared = edges[0].keys() & edges[1].keys()
                    if not permits_even_degree(newton_widths(edges, shared)):
                        prime_counts["newton"] += 1
                        continue
                    if not permits_even_degree(residual_widths(weights, factors, edges, shared, prime)):
                        prime_counts["first_residual_beyond_newton"] += 1
                        continue
                    if lift_witness(weights, prime) is None:
                        prime_counts["valuation_lift_beyond_first_residual"] += 1
                        continue
                    prime_counts["survive_older_tests"] += 1
                    assert direct_valuations(rows, prime, ORDERS) == weights
                    charts = tuple(reduced_matrices(sylvester(weights)))
                    for digits in range(1, DIGITS + 1):
                        modulus = prime ** digits
                        units = unit_arrays(factors, prime, modulus)
                        witness = rank_certificate(charts, sylvester(units), prime, digits)
                        if witness is not None:
                            assert direct_unit_arrays(rows, prime, modulus) == units
                            prime_counts["unit_residues_beyond_all_older_tests"] += 1
                            precision_counts[digits] += 1
                            profile_keys.add((index, multiplicity, offset))
                            key = f"{index}/{multiplicity}/{offset[0]}/{offset[1]}/{prime}"
                            witnesses[key] = [digits, *witness]
                            break
    return {
        "prime_tests": dict(sorted(prime_counts.items())),
        "first_certified_digits": {str(k): v for k, v in sorted(precision_counts.items())},
        "profiles_with_extra_certificates": len(profile_keys),
        "witness_layout": ["digits", "removed_row", "removed_column", "maximum_smith_exponent", "smith_sum"],
        "witnesses": witnesses,
        "progression": progression_certificate(data["targets"][21]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="print new evidence")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without Python's optimization flag.")
    small_control()
    evidence = evaluate()
    if args.record:
        print(json.dumps(evidence, indent=2))
    else:
        assert evidence == json.loads(RECEIPT.read_text())
        print("PASS: terminal-fifteen unit certificates and the infinite first-digit progression.")
        print(json.dumps({key: evidence[key] for key in ("prime_tests", "first_certified_digits", "profiles_with_extra_certificates")}))


if __name__ == "__main__":
    main()
