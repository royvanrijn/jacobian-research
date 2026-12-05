#!/usr/bin/env python3
"""Check stable depth-sixteen middle-mask indices using literal factorial products."""

import argparse
from pathlib import Path
import re


P = 257
DEPTH = 16
WIDTH = 2 * P
GUARD = P**9
MODULUS = P**17
UPPER = MODULUS // GUARD
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}
FREE_SITES = tuple(j for j in range(P) if j not in ANCHORS)[:240]
FREE_MASK = sum(1 << j for j in FREE_SITES)
BATCH = re.compile(
    r"Batch (\d+): third parents (\d+)/(\d+), "
    r"cumulative root matches (\d+), emitted witnesses (\d+)"
)


def read_log(path):
    samples = {}
    batches = []
    for line in path.read_text().splitlines():
        if line.startswith("Middle sample "):
            _, _, index, top, low, mask = line.split()
            index = int(index)
            assert index not in samples
            samples[index] = (int(mask, 16), int(low) + (int(top) << 64))
        elif line.startswith("Batch "):
            match = BATCH.fullmatch(line)
            assert match
            batch = tuple(map(int, match.groups()))
            assert batch[0] == len(batches)
            batches.append(batch)
    assert samples and batches
    return samples, batches


def literal_weights(parameter):
    start = P**DEPTH * parameter - WIDTH
    weights = [1]
    derivatives = [0]
    for j in range(1, P):
        factor = start + j
        derivatives.append((derivatives[-1] * factor + weights[-1]) % P)
        weights.append(weights[-1] * factor % MODULUS)
    return weights, derivatives


def audit(zero_log, one_log, parameter):
    zero, zero_batches = read_log(zero_log)
    one, one_batches = read_log(one_log)
    assert zero.keys() == one.keys()
    assert zero_batches == one_batches

    values = {u: literal_weights(u) for u in (0, 1, parameter)}
    for index, (mask, base) in zero.items():
        paired, next_value = one[index]
        assert paired == mask and mask & ~FREE_MASK == 0
        sites = [j for j in FREE_SITES if (mask >> j) & 1]
        literal = {u: sum(weights[j] for j in sites) % MODULUS
                   for u, (weights, _) in values.items()}
        assert all(total % GUARD == 0 for total in literal.values())
        assert (base, next_value) == (literal[0] // GUARD, literal[1] // GUARD)

        delta = (next_value - base) % UPPER
        slope = sum(values[0][1][j] for j in sites) % P
        assert delta == P**7 * slope
        assert (base + parameter * delta) % UPPER == literal[parameter] // GUARD

    print(f"{len(zero)} index-matched physical masks at u=0, 1, {parameter}")
    print(f"{zero_batches[-1][3]} matched records in {len(zero_batches)} batches")


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks")

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zero_log", type=Path)
    parser.add_argument("one_log", type=Path)
    parser.add_argument("--parameter", type=int, required=True)
    args = parser.parse_args()
    if not 0 <= args.parameter < P**2:
        parser.error("parameter must lie between 0 and p^2-1")
    audit(args.zero_log, args.one_log, args.parameter)


if __name__ == "__main__":
    main()
