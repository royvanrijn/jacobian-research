#!/usr/bin/env python3
"""Check the distinct-slope menu obstruction on the frozen terminal-15 sample."""

from collections import Counter
from itertools import combinations
import json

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


def census(targets):
    counts = Counter()
    for target in targets:
        for multiplicity in MULTIPLICITIES:
            for offset in PERTURBATIONS:
                rows = Counter(map(tuple, target["core"]))
                rows += tail_rows(target, multiplicity, offset)
                for _, arrays, _ in prime_inputs(rows, ORDERS[0]):
                    counts["prime_profile_tests"] += 1
                    edges = tuple(map(polygon, arrays))
                    common_slopes = sorted(edges[0].keys() & edges[1].keys())
                    counts[f"shared_{len(common_slopes)}"] += 1
                    for slopes in combinations(common_slopes, 2):
                        faces = tuple(tuple(hull[slope] for slope in slopes) for hull in edges)
                        if any(len(edge_support(ordinates, slope, *face)) != 2
                               for ordinates, pair in zip(arrays, faces)
                               for slope, face in zip(slopes, pair)):
                            continue
                        counts["two_slopes_with_four_binomial_faces"] += 1
                        if all(sum(right) - sum(left) == order
                               for order, (left, right) in zip(ORDERS, faces)):
                            counts["gaussian_neutral_pairs"] += 1
    return counts


def main():
    counts = census(json.loads(RECEIPT.read_text())["targets"])
    expected = Counter(
        prime_profile_tests=20662,
        shared_0=2599,
        shared_1=17449,
        shared_2=588,
        shared_3=26,
        two_slopes_with_four_binomial_faces=61,
    )
    if counts != expected:
        raise AssertionError((counts, expected))
    print("Terminal 15:", dict(sorted(counts.items())))
    print("No pair with four binomial faces passed Gaussian neutrality.")


if __name__ == "__main__":
    main()
