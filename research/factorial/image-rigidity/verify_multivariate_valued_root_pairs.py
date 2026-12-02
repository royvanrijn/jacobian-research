#!/usr/bin/env python3
"""Replay the complete two-root valuation test on terminal-fifteen probes."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import lcm
import json
from pathlib import Path

from verify_multivariate_tropical_sylvester import (
    MULTIPLICITIES,
    ORDERS,
    PERTURBATIONS,
    RECEIPT as PROBE_RECEIPT,
    direct_valuations,
    edge_support,
    newton_widths,
    permits_even_degree,
    polygon,
    prime_inputs,
    residual_widths,
    sylvester,
    tail_rows,
    tropically_nonsingular_minor,
)

RECEIPT = Path(__file__).with_name("multivariate_valued_root_pairs_verification.json")


def power_exponent(integer, prime):
    power = 0
    while integer % prime == 0:
        integer //= prime
        power += 1
    return power


def determinant_groups(weights, order, prime):
    """Retain the least pair sum and compulsory positions in each class."""
    groups = {}
    for i, j in combinations(range(len(weights)), 2):
        difference = j - i
        if difference % order:
            valuation_class = -1
        else:
            valuation_class = power_exponent(difference, prime) if prime is not None else 0
        total = weights[i] + weights[j]
        current = groups.get(valuation_class)
        if current is None or total < current[0]:
            groups[valuation_class] = total, {i, j}
        elif total == current[0]:
            current[1].intersection_update((i, j))
    return groups


def line(group, prime, torsion, interior):
    """Return the additive valuation intercept and slope on an open depth interval."""
    if group == -1:
        return Fraction(0), 0
    if prime is None:
        return Fraction(0), 1
    if torsion > group:
        stop = Fraction(1, (prime - 1) * prime ** (torsion - 1))
        if interior < stop:
            return Fraction(0), prime ** group
        return prime ** group * stop, 0
    intercept, slope = Fraction(0), 1
    for level in range(1, group + 1):
        totient = (prime - 1) * prime ** (level - 1)
        if interior < Fraction(1, totient):
            slope += totient
        else:
            intercept += 1
    return intercept, slope


def infinity_value(group, prime, torsion):
    if group == -1:
        return Fraction(0)
    if prime is None or torsion <= group:
        return None
    return Fraction(prime ** group, (prime - 1) * prime ** (torsion - 1))


def no_compulsory_position(weighted_positions):
    least = None
    common = set()
    for value, positions in weighted_positions:
        if least is None or value < least:
            least, common = value, set(positions)
        elif value == least:
            common.intersection_update(positions)
    return least is not None and not common


def depth_witness(group_lists, order, prime, torsion, stops):
    """A positive rational depth or 'infinity', or None for an empty menu."""
    # When residue order and closest torsion order are both one, an
    # infinite depth would give two equal roots.
    if order != 1 or torsion:
        def retained(groups):
            return (
                (base + value, positions)
                for group, (base, positions) in groups.items()
                if (value := infinity_value(group, prime, torsion)) is not None
            )

        if all(no_compulsory_position(retained(groups)) for groups in group_lists):
            return "infinity"

    for left, right in zip([Fraction(0), *stops], [*stops, None]):
        interior = (left + right) / 2 if right is not None else left + 1
        lines = []
        test_points = {left}
        if right is not None:
            test_points.add(right)
        for groups in group_lists:
            degree_lines = []
            for group, (base, positions) in groups.items():
                intercept, slope = line(group, prime, torsion, interior)
                degree_lines.append((base + intercept, slope, positions))
            lines.append(degree_lines)
            for (a, b, _), (c, d, _) in combinations(degree_lines, 2):
                if b != d:
                    point = (c - a) / (b - d)
                    if point > left and (right is None or point < right):
                        test_points.add(point)

        ordered = sorted(test_points)
        tests = [point for point in ordered if point > 0]
        tests.extend((a + b) / 2 for a, b in zip(ordered, ordered[1:]))
        if right is None:
            tests.append(ordered[-1] + 1)
        for depth in sorted(tests):
            if all(no_compulsory_position((a + b * depth, pos) for a, b, pos in block) for block in lines):
                return str(depth)
    return None


def lift_witness(arrays, prime):
    """Decide whether two distinct roots can be shared by some valuation lifts."""
    edges = tuple(map(polygon, arrays))
    shared = edges[0].keys() & edges[1].keys()
    if not shared:
        return None
    if len(shared) > 1:
        return ["distinct slopes"]

    slope = next(iter(shared))
    faces = [edge_support(weights, slope, *edges[j][slope]) for j, weights in enumerate(arrays)]
    if min(face[-1] - face[0] for face in faces) < 2:
        return None
    binomial_widths = [face[-1] - face[0] for face in faces if len(face) == 2]
    if not binomial_widths:
        return ["generic unit residues"]

    normalized = []
    for weights in arrays:
        values = [weight - slope * k for k, weight in enumerate(weights)]
        minimum = min(values)
        normalized.append([value - minimum for value in values])
    max_gap = max(len(weights) - 1 for weights in arrays)
    max_power = 0
    if prime is not None:
        while prime ** (max_power + 1) <= max_gap:
            max_power += 1
    stops = sorted(Fraction(1, (prime - 1) * prime ** level) for level in range(max_power))
    for order in range(1, min(binomial_widths) + 1):
        if any(width % order for width in binomial_widths):
            continue
        if (prime is None and order == 1) or (prime is not None and order % prime == 0):
            continue
        groups = [determinant_groups(values, order, prime) for values in normalized]
        for torsion in range(max_power + 1):
            depth = depth_witness(groups, order, prime, torsion, stops)
            if depth is not None:
                return [order, torsion, depth]
    return None


def check_small_cases():
    # r=2 in characteristic zero requires the first off-parity minimum.
    # In residue characteristic two the common ratio can instead be
    # close to a root of 2-power order.
    pair = ((0, 3, 0), (0, 1, 0, 2))
    assert lift_witness(pair, None) is None
    assert lift_witness(pair, 2) is None
    assert lift_witness(((0, 1, 0), (0, 1, 0, 2)), None) == [2, 0, "1"]
    assert lift_witness(((0, 1, 0), (0, 1, 0, 2)), 2) is not None
    # Equality of ordinariness residue orders and on-class weights:
    # common residual binomials of widths two and three can share two
    # distinct lifted roots only in a compatible positive residue characteristic.
    assert lift_witness(((0, 1, 0), (0, 1, 1, 0)), None) is None
    # Generic residue choices with three points on each face.
    assert lift_witness(((0, 0, 0), (0, 0, 0, 0)), 2)
    assert lift_witness(((0, -1, 0), (0, -1, 0, 4)), 2) == ["distinct slopes"]


def polynomial_progression_certificate(target):
    """Check all affine data for the p=2 progression in the written proof."""
    prime, start, offset = 2, 64, (1, -1)
    assert target["core"] == [[2, 5], [7, 3]]
    assert (target["tau_micro"], target["lambda_micro"], target["h"]) == (500000, -71741, 1)
    tail = tail_rows(target, start, offset)
    assert tail == Counter({(304, 305): 65, (223, 222): 64})
    arguments = [
        order * min(a, b) + k
        for a, b in tail
        for order in ORDERS
        for k in range(1, order + 1)
    ]
    greatest_valuation = max(power_exponent(value, prime) for value in arguments)
    period = lcm(428259, 571741)
    assert period == 244853228919
    for denominator in (428259, 571741):
        assert (2 * 10**6 * period // denominator) % prime**(greatest_valuation + 1) == 0

    core = Counter(map(tuple, target["core"]))
    base = direct_valuations(core + tail, prime, ORDERS)
    binomial = direct_valuations(Counter(), prime, ORDERS)
    unit_tails = direct_valuations(Counter({row: 1 for row in tail}), prime, ORDERS)
    rates = tuple(tuple(a - b for a, b in zip(left, right)) for left, right in zip(unit_tails, binomial))

    def at(shift):
        return tuple(tuple(a + shift * b for a, b in zip(block, rate)) for block, rate in zip(base, rates))

    assert at(period) == direct_valuations(core + tail_rows(target, start + period, offset), prime, ORDERS)
    edge_blocks = tuple(map(polygon, base))
    slope = Fraction(-3, 8)
    assert edge_blocks[0].keys() & edge_blocks[1].keys() == {slope}
    rate_edges = []
    normalized = []
    weight_rates = []
    for edge_block, block, rate_block in zip(edge_blocks, base, rates):
        edge_rates = {}
        for edge_slope, (left, right) in edge_block.items():
            derivative = Fraction(rate_block[right] - rate_block[left], right - left)
            edge_rates[edge_slope] = derivative
            assert all(rate_block[k] - rate_block[left] >= derivative * (k - left) for k in range(len(block)))
        rate_edges.append(edge_rates)
        assert edge_block[slope] == (3, 11)
        assert edge_support(block, slope, 3, 11) == [3, 11]
        assert edge_rates[slope] == 0
        normalized.append([value - block[3] - slope * (k - 3) for k, value in enumerate(block)])
        weight_rates.append([rate - rate_block[3] for rate in rate_block])
    for low, high in ((a, b) for a in rate_edges[0] for b in rate_edges[1]):
        assert low == high == slope or (low - high) * (rate_edges[0][low] - rate_edges[1][high]) >= 0

    # Compare each h=0,1,2,3 bin with the bound in the written proof.
    expected = [
        {0: (Fraction(1017, 8), {6}), 1: (Fraction(251, 4), {5}), 2: (Fraction(5, 2), {7}), 3: (Fraction(0), {3, 11})},
        {0: (Fraction(37, 8), {2}), 1: (Fraction(263, 4), {5}), 2: (Fraction(3, 2), {7}), 3: (Fraction(0), {3, 11})},
    ]
    for block, rate_block, expected_groups in zip(normalized, weight_rates, expected):
        assert min(rate_block) == 0
        assert determinant_groups(block, 1, prime) == expected_groups
    for order_index, groups in ((0, (2, 3)), (1, (0, 2, 3))):
        for group in groups:
            assert any(
                power_exponent(j - i, prime) == group
                and weight_rates[order_index][i] == weight_rates[order_index][j] == 0
                and normalized[order_index][i] + normalized[order_index][j] == expected[order_index][group][0]
                for i, j in combinations(range(len(base[order_index])), 2)
            )

    # Once shift exceeds the maximum intercept difference, all minor
    # comparisons are lexicographic in (slope, intercept).
    size = sum(ORDERS) - 1
    lexicographic_threshold = 2 * size * max(abs(value) for block in base for value in block) + 1
    assert period > lexicographic_threshold
    for shift in (0, lexicographic_threshold):
        arrays = at(shift)
        assert lift_witness(arrays, prime) is None
        assert tropically_nonsingular_minor(sylvester(arrays)) is None
    return {
        "start": start,
        "period": period,
        "initial_tail_rows": [[*row, count] for row, count in sorted(tail.items())],
        "largest_ramp_valuation": greatest_valuation,
        "lexicographic_threshold": lexicographic_threshold,
        "initial_weights": [list(block) for block in base],
        "weight_rates": [list(block) for block in rates],
        "shared_slope": str(slope),
    }


def evaluate():
    data = json.loads(PROBE_RECEIPT.read_text())
    prime_counts = Counter()
    profile_counts = Counter()
    comparisons = {}
    for index, target in enumerate(data["targets"]):
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                tail = tail_rows(target, multiplicity, offset)
                rows = Counter(map(tuple, target["core"])) + tail
                reported = set()
                for prime, arrays, factors in prime_inputs(rows, ORDERS[0]):
                    prime_counts["tested"] += 1
                    edges = tuple(map(polygon, arrays))
                    shared = edges[0].keys() & edges[1].keys()
                    width = newton_widths(edges, shared)
                    if not permits_even_degree(width):
                        prime_counts["newton"] += 1
                        reported.add("newton")
                        continue
                    mixed_lift = lift_witness(arrays, prime)
                    equicharacteristic_lift = lift_witness(arrays, None)
                    if mixed_lift is None:
                        prime_counts["mixed_beyond_newton"] += 1
                        reported.add("mixed_beyond_newton")
                    if equicharacteristic_lift is None:
                        prime_counts["equicharacteristic_no_lift_beyond_newton"] += 1
                        reported.add("equicharacteristic_no_lift_beyond_newton")
                    if bool(mixed_lift) != bool(equicharacteristic_lift):
                        prime_counts["different_lift_decisions"] += 1
                    if mixed_lift is not None and equicharacteristic_lift is not None:
                        continue
                    residual = residual_widths(arrays, factors, edges, shared, prime)
                    residual_success = not permits_even_degree(residual)
                    tropical_success = tropically_nonsingular_minor(sylvester(arrays)) is not None
                    if tropical_success:
                        assert mixed_lift is None and equicharacteristic_lift is None
                    if not tropical_success and mixed_lift is None:
                        prime_counts["mixed_beyond_newton_and_tropical"] += 1
                    if not residual_success and mixed_lift is None:
                        prime_counts["mixed_beyond_newton_and_residual"] += 1
                    if not tropical_success and not residual_success and mixed_lift is None:
                        prime_counts["mixed_beyond_all_three"] += 1
                        reported.add("mixed_beyond_all_three")
                    key = f"{index}/{multiplicity}/{offset[0]}/{offset[1]}/{prime}"
                    comparisons[key] = {
                        "mixed_lift": mixed_lift,
                        "equicharacteristic_lift": equicharacteristic_lift,
                        "tropical_success": tropical_success,
                        "residual_success": residual_success,
                    }
                profile_counts["tested"] += 1
                profile_counts.update(reported)
    return {
        "prime_tests": dict(sorted(prime_counts.items())),
        "profile_tests": dict(sorted(profile_counts.items())),
        "comparisons": comparisons,
        "progression": polynomial_progression_certificate(data["targets"][25]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="recompute and print new evidence instead of comparing it")
    arguments = parser.parse_args()
    check_small_cases()
    actual = evaluate()
    if arguments.record:
        print(json.dumps(actual, indent=2))
    else:
        assert actual == json.loads(RECEIPT.read_text())
        print("PASS: valued root-pair replay matches terminal-fifteen evidence.")
        print(json.dumps({"prime_tests": actual["prime_tests"], "profile_tests": actual["profile_tests"]}))


if __name__ == "__main__":
    main()
