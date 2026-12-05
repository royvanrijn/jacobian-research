#!/usr/bin/env python3
"""Replay adaptive matched factorial witnesses on the 257 neighboring classes."""

import argparse
from collections import Counter, deque
from fractions import Fraction
import lzma
from pathlib import Path

from verify_erdos404_depth16_matched_transport import (
    ANCHORS,
    COARSE,
    GUARD,
    MIDDLE,
    MODULUS,
    P,
    TARGETS,
    WIDTH,
    evaluate,
)

CARRIES = 369
ALLOWED = ((1 << P) - 1) ^ ANCHORS
CASES = (
    (P**16, "erdos404_prime257_depth16_matched_transport_sweep.txt.xz"),
    (P**21, "erdos404_prime257_depth16_matched_transport_overdivisible_sweep.txt.xz"),
)


def weights_at_base(boundary):
    start = boundary - WIDTH
    weights = [1]
    derivatives = [0]
    for j in range(1, WIDTH):
        step = start + j
        derivatives.append((derivatives[-1] * step + weights[-1]) % P)
        weights.append(weights[-1] * step % MODULUS)
    return weights, derivatives


def exact_transport(row_supports):
    source = CARRIES + P
    sink = source + 1
    graph = [[] for _ in range(sink + 1)]

    def add_edge(left, right, capacity):
        graph[left].append([right, len(graph[right]), capacity])
        graph[right].append([left, len(graph[left]) - 1, 0])

    for row, digits in enumerate(row_supports):
        add_edge(source, row, P)
        for digit in digits:
            add_edge(row, CARRIES + digit, P)
    for digit in range(P):
        add_edge(CARRIES + digit, sink, CARRIES)

    def distances():
        dist = [-1] * len(graph)
        dist[source] = 0
        queue = deque([source])
        while queue:
            vertex = queue.popleft()
            for neighbor, _, remaining in graph[vertex]:
                if remaining and dist[neighbor] < 0:
                    dist[neighbor] = dist[vertex] + 1
                    queue.append(neighbor)
        return dist

    def send(vertex, amount):
        if vertex == sink:
            return amount
        edges = graph[vertex]
        while cursors[vertex] < len(edges):
            edge_index = cursors[vertex]
            neighbor, reverse_index, remaining = edges[edge_index]
            if remaining and dist[neighbor] == dist[vertex] + 1:
                routed = send(neighbor, min(amount, remaining))
                if routed:
                    edges[edge_index][2] -= routed
                    graph[neighbor][reverse_index][2] += routed
                    return routed
            cursors[vertex] += 1
        return 0

    flow = 0
    while (dist := distances())[sink] >= 0:
        cursors = [0] * len(graph)
        while routed := send(source, P * CARRIES):
            flow += routed
    return flow, graph


def maximum_transport(row_supports):
    return exact_transport(row_supports)[0]


def decode_target(records, target, weights, derivatives, carry_masks):
    label, target_text = next(records).split()
    assert label == "target" and int(target_text) == target
    unit, rem = divmod(weights[3 * P], P**3)
    assert rem == 0 and unit % P
    inverse = pow(unit, -1, P)
    wanted = GUARD * unit * target % MODULUS

    low_parts = []
    row_slopes = []
    for row, carry in enumerate(carry_masks):
        label, row_text, early_text, late_text = next(records).split()
        assert label == "outer" and int(row_text) == row
        masks = carry, int(early_text, 16), int(late_text, 16)
        (carry_sum, carry_slope), (early_sum, early_slope), (late_sum, late_slope) = (
            evaluate(weights, derivatives, mask, layer, ALLOWED)
            for layer, mask in enumerate(masks)
        )
        partial = carry_sum + early_sum + late_sum
        assert (partial - wanted) % P**17 == 0
        assert early_slope == late_slope == 0
        low_parts.append(partial)
        row_slopes.append(carry_slope * inverse % P)

    label, count = next(records).split()
    assert label == "edges" and int(count) > 0
    row_intercepts = [set() for _ in carry_masks]
    affine_pairs = set()
    for _ in range(int(count)):
        row, digit, early_text, middle_text = next(records).split()
        row, digit = int(row), int(digit)
        assert 0 <= row < CARRIES and 0 <= digit < P
        assert digit not in row_intercepts[row]
        early, middle = int(early_text, 16), int(middle_text, 16)
        early_sum, early_slope = evaluate(weights, derivatives, early, 3, ALLOWED)
        middle_sum, middle_slope = evaluate(weights, derivatives, middle, 4, MIDDLE)
        assert early_slope == middle_slope == 0
        assert (low_parts[row] + early_sum + middle_sum - wanted
                - COARSE * unit * digit) % MODULUS == 0
        row_intercepts[row].add(digit)
        affine_pairs.add((digit, row_slopes[row]))
    return row_intercepts, row_slopes, affine_pairs


def shifted_supports(row_intercepts, row_slopes, h):
    return [{(a + h * b) % P for a in intercepts}
            for intercepts, b in zip(row_intercepts, row_slopes, strict=True)]


def verify_target(records, target, weights, derivatives, carry_masks):
    row_intercepts, row_slopes, affine_pairs = decode_target(
        records, target, weights, derivatives, carry_masks
    )

    # Adding h*p^20 to N leaves the matched coarse labels fixed. The
    # derivative terms add h times the row slope to each fine digit.
    # The core unit changes by a multiple of p^17, which vanishes
    # modulo p^21 after multiplication by the target guard.
    for h in range(P):
        supports = shifted_supports(row_intercepts, row_slopes, h)
        assert maximum_transport(supports) == P * CARRIES, (target, h)

    # For any probability law on these affine points, the sum of the
    # collision excesses over h is bounded below by
    # (p - maximum number of intercepts per slope) / number of points.
    _, top = Counter(b for _, b in affine_pairs).most_common(1)[0]
    pooled_lower = Fraction(P - top, len(affine_pairs))
    assert pooled_lower > Fraction(1, P - 1)
    edge_count = sum(map(len, row_intercepts))
    print(f"target {target} verified {P} classes via {edge_count} physical edges")
    print(f"{len(affine_pairs)} affine points, max slope class {top}, "
          f"fixed-law total collision excess at least {pooled_lower}")


def read_carry_masks(here):
    carry_file = here / "erdos404_prime257_depth16_auxiliary_masks.txt"
    carry_masks = [int(line.split()[-1], 16) for line in carry_file.read_text().splitlines()]
    assert len(carry_masks) == len(set(carry_masks)) == CARRIES
    return carry_masks


def emit_graphs(here, carry_masks):
    for boundary, name in CASES:
        weights, derivatives = weights_at_base(boundary)
        with lzma.open(here / name, "rt") as records:
            for target in TARGETS:
                intercepts, slopes, _ = decode_target(
                    records, target, weights, derivatives, carry_masks
                )
                for h in range(P):
                    rows = shifted_supports(intercepts, slopes, h)
                    print("\n".join(f"{len(row)} " + " ".join(map(str, sorted(row)))
                                    for row in rows))
            assert next(records, None) is None


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks")

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", action="store_true",
                        help="emit literal-checked graph rows for the spectral replay")
    args = parser.parse_args()
    here = Path(__file__).parent
    carry_masks = read_carry_masks(here)
    if args.graphs:
        emit_graphs(here, carry_masks)
        return
    for boundary, name in CASES:
        weights, derivatives = weights_at_base(boundary)
        print(f"N={boundary} modulo p^20")
        with lzma.open(here / name, "rt") as records:
            for target in TARGETS:
                verify_target(records, target, weights, derivatives, carry_masks)
            assert next(records, None) is None


if __name__ == "__main__":
    main()
