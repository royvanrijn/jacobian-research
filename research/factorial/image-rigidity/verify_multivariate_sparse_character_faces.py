#!/usr/bin/env python3
"""Check symmetric four-slot face patterns on the frozen terminal-15 probes."""

from collections import Counter
from fractions import Fraction
import json
from math import gcd

from verify_multivariate_tropical_sylvester import (
    MULTIPLICITIES,
    ORDERS,
    PERTURBATIONS,
    RECEIPT,
    edge_support,
    polygon,
    prime_inputs,
    tail_rows,
)

EXPECTED = [
    (
        18,
        64,
        (0, 0),
        7,
        Fraction(0),
        ((5, 6, 8, 9), (4, 6, 9, 11)),
        ((3,), (2, 5)),
    ),
    (
        20,
        16,
        (0, 0),
        31,
        Fraction(0),
        ((4, 5, 9, 10), (0, 1, 14, 15)),
        ((5,), (2, 7, 14)),
    ),
]


def eligible_orders(face, prime):
    """Orders dividing both within-class gaps and separating the classes."""
    low, inner_low, inner_high, high = face
    separation = high - low
    # The outer coefficients have positive exponents and the inner
    # coefficients have negative exponents. The two pairings have
    # equal within-class gaps on the left and right by symmetry.
    gaps = inner_low - low, inner_high - low
    return tuple(
        order
        for order in range(2, max(gaps) + 1)
        if gcd(order, prime) == 1
        and any(gap % order == 0 for gap in gaps)
        and separation % order != 0
    )


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's optimization flag.")
    targets = json.loads(RECEIPT.read_text())["targets"]
    counts = Counter()
    candidates = []
    for index, target in enumerate(targets):
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                rows = Counter(map(tuple, target["core"])) + tail_rows(target, multiplicity, offset)
                for prime, weights, _ in prime_inputs(rows, ORDERS[0]):
                    counts["prime_tests"] += 1
                    edges = tuple(map(polygon, weights))
                    shared = edges[0].keys() & edges[1].keys()
                    for slope in sorted(shared):
                        faces = tuple(
                            tuple(edge_support(weight, slope, *edge[slope]))
                            for weight, edge in zip(weights, edges)
                        )
                        counts["particular_faces"] += faces == ((3, 6, 8, 11), (2, 5, 10, 13))
                        if any(len(face) != 4 for face in faces):
                            continue
                        counts["four_slots_in_each"] += 1
                        if any(
                            face[0] + face[3] != order or face[1] + face[2] != order
                            for face, order in zip(faces, ORDERS)
                        ):
                            continue
                        counts["symmetric_in_each"] += 1
                        normalized_radii = tuple(
                            (
                                (Fraction(order, 2) - face[1]) / order,
                                (Fraction(order, 2) - face[0]) / order,
                            )
                            for face, order in zip(faces, ORDERS)
                        )
                        if any(upper < lower for lower, upper in zip(*normalized_radii)):
                            continue
                        orders = tuple(eligible_orders(face, prime) for face in faces)
                        counts["ordered_scaled_radii"] += 1
                        counts["shared_residue_order"] += bool(set(orders[0]) & set(orders[1]))
                        candidates.append((index, multiplicity, offset, prime, slope, faces, orders))
    assert candidates == EXPECTED
    assert counts == {
        "prime_tests": 20662,
        "particular_faces": 0,
        "four_slots_in_each": 72,
        "symmetric_in_each": 10,
        "ordered_scaled_radii": 2,
        "shared_residue_order": 0,
    }
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    main()
