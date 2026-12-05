#!/usr/bin/env python3
"""Check the exact Hall margins of the depth-sixteen matched witness graphs."""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from math import factorial, prod
import lzma
from pathlib import Path

from verify_erdos404_depth16_matched_transport_sweep import (
    CARRIES,
    CASES,
    P,
    TARGETS,
    decode_target,
    exact_transport,
    read_carry_masks,
    shifted_supports,
    weights_at_base,
)

MARGIN = 33
EQUALITY_DIGITS = (224, 237)
EXPECTED_NEIGHBORS = ({284, 358}, {145, 284})


def reachable_count(edges):
    start = CARRIES
    reachable = {start}
    pending = deque([start])
    while pending:
        for neighbor in edges[pending.popleft()]:
            if neighbor not in reachable:
                reachable.add(neighbor)
                pending.append(neighbor)
    return sum(vertex >= CARRIES for vertex in reachable)


def certify_margin(row_supports):
    flow, residual = exact_transport(row_supports)
    assert flow == P * CARRIES
    count = CARRIES + P
    forward = [[] for _ in range(count)]
    backward = [[] for _ in range(count)]

    def add(source, destination):
        forward[source].append(destination)
        backward[destination].append(source)

    for row, digits in enumerate(row_supports):
        for digit in digits:
            add(row, CARRIES + digit)
    for vertex in range(CARRIES, count):
        for row, _, mass in residual[vertex]:
            if row < CARRIES and mass >= MARGIN:
                add(vertex, row)

    # Every nonempty proper digit set D has a directed path entering it
    # from another digit. Putting all its neighboring carries on D's
    # side means an entering edge must be a digit-to-carry edge.
    # The sum of the entering flows is P*|neighbors(D)|-CARRIES*|D|.
    assert reachable_count(forward) == reachable_count(backward) == P


def digit_neighborhoods(row_supports):
    neighborhoods = [set() for _ in range(P)]
    for row, digits in enumerate(row_supports):
        for digit in digits:
            neighborhoods[digit].add(row)
    return neighborhoods


def verify_equality(row_supports, neighborhoods):
    a, b = EQUALITY_DIGITS
    assert (neighborhoods[a], neighborhoods[b]) == EXPECTED_NEIGHBORS
    assert P * len(neighborhoods[a] | neighborhoods[b]) - 2 * CARRIES == MARGIN

    # Removing a single legal edge can leave every digit represented
    # while making exact uniform transport impossible.
    affected = 358
    modified = [digits - {a} if row == affected else digits
                for row, digits in enumerate(row_supports)]
    after = digit_neighborhoods(modified)
    assert all(modified) and all(after)
    assert P * len(after[a] | after[b]) - 2 * CARRIES == -224


def verify_spare_walk():
    digits = (
        -40, -43, -47, -58, -44, -51, -48, -55, -53, -55,
        -53, -53, -58, -58, -55, 56, 58, 58, 58, 58,
    )
    constant = sum(c * (factorial(19) // factorial(19 - i))
                   for i, c in enumerate(digits))
    assert constant == P**8 and max(map(abs, digits)) == 58
    numerator = prod(-d for d in range(20, 3 * P))
    unit, remainder = divmod(numerator, P**2)
    assert remainder == 0
    modulus = P**7
    ratio = unit * pow(10**10, -1, modulus) % modulus
    assert ratio == 22_631_234_867_143_585
    assert min(ratio, modulus - ratio) > 2 * max(map(abs, digits))


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks")

    verify_spare_walk()
    here = Path(__file__).parent
    carry_masks = read_carry_masks(here)
    graph_count = 0
    vulnerable_graphs = 0
    degree_two_digits = 0
    minimum_row_degree, maximum_row_degree = P, 0
    minimum_digit_degree, maximum_digit_degree = CARRIES, 0
    maximum_codegree = 0
    equality_checked = False

    for boundary, name in CASES:
        weights, derivatives = weights_at_base(boundary)
        with lzma.open(here / name, "rt") as records:
            for target in TARGETS:
                intercepts, slopes, _ = decode_target(
                    records, target, weights, derivatives, carry_masks
                )
                for h in range(P):
                    row_supports = shifted_supports(intercepts, slopes, h)
                    certify_margin(row_supports)
                    neighborhoods = digit_neighborhoods(row_supports)
                    row_degrees = list(map(len, row_supports))
                    digit_degrees = list(map(len, neighborhoods))
                    minimum_row_degree = min(minimum_row_degree, min(row_degrees))
                    maximum_row_degree = max(maximum_row_degree, max(row_degrees))
                    minimum_digit_degree = min(minimum_digit_degree, min(digit_degrees))
                    maximum_digit_degree = max(maximum_digit_degree, max(digit_degrees))
                    codegrees = Counter(pair for digits in row_supports
                                        for pair in combinations(sorted(digits), 2))
                    maximum_codegree = max(maximum_codegree, max(codegrees.values()))
                    degree_two_digits += digit_degrees.count(2)
                    vulnerable_graphs += 2 in digit_degrees
                    graph_count += 1
                    if boundary == P**16 and target == 0 and h == 140:
                        verify_equality(row_supports, neighborhoods)
                        equality_checked = True
            assert next(records, None) is None

    assert graph_count == 1028 and equality_checked
    assert (minimum_row_degree, maximum_row_degree) == (2, 15)
    assert (minimum_digit_degree, maximum_digit_degree) == (2, 25)
    assert maximum_codegree == 6
    assert (degree_two_digits, vulnerable_graphs) == (1198, 708)
    print(f"Minimum Hall margin across {graph_count} graphs is {MARGIN} "
          f"(probability margin {Fraction(MARGIN, P*CARRIES)})")
    print(f"Equality at N=p^16+140*p^20, target 0, digits {EQUALITY_DIGITS}")
    print(f"{2*degree_two_digits} single-edge deletions in {vulnerable_graphs} graphs "
          "violate a singleton Hall cut while preserving all row and digit support")


if __name__ == "__main__":
    main()
