#!/usr/bin/env python3
"""Verify a scalar or uniform affine size-ten lift in the 328-term window."""

import argparse
from pathlib import Path
import re

from verify_erdos404_prime41_size8 import ANCHOR_OFFSETS, PRIME


INPUT = Path(__file__).with_name("erdos404_prime41_size10_first_boundary.txt")
PREFIX = 5 * PRIME
WIDTH = 8 * PRIME
LOW = PRIME**16
FULL = PRIME * LOW
BOUNDARY = PRIME**10


def window_weights(boundary: int) -> list[int]:
    weights = [1]
    for offset in range(1, WIDTH):
        factor = boundary - WIDTH + offset
        weights.append(weights[-1] * factor % FULL)
    return weights


def reserved_anchors(weights: list[int]) -> int:
    reserved = 0
    for layer in range(5):
        start = layer * PRIME
        scale = PRIME**layer
        support = {0}
        for offset in ANCHOR_OFFSETS:
            term = start + offset
            if weights[term] % scale:
                raise ValueError(f"incorrect valuation in ordinary layer {layer}")
            digit = weights[term] // scale % PRIME
            support |= {(value + digit) % PRIME for value in support}
            reserved |= 1 << term
        if len(support) != PRIME:
            raise ValueError(f"ordinary anchors miss a digit in layer {layer}")
    return reserved


def read_masks(path: Path, reserved: int) -> list[tuple[int, ...]]:
    indices = []
    previous = -1
    for line in path.read_text(encoding="ascii").splitlines():
        if not re.fullmatch(r"[0-9a-f]{52}", line):
            raise ValueError("a witness is not a fixed-width hexadecimal mask")
        mask = int(line, 16)
        if mask <= previous or (mask >> PREFIX) or (mask & reserved):
            raise ValueError("a witness is out of order or uses a reserved term")
        previous = mask
        indices.append(tuple(bit for bit in range(PREFIX) if (mask >> bit) & 1))
    if not indices:
        raise ValueError("the witness file is empty")
    return indices


def subset_values(weights: list[int], indices: list[tuple[int, ...]]) -> list[int]:
    return [sum(weights[i] for i in mask) % FULL for mask in indices]


def verify_scalar(path: Path, parameter: int) -> None:
    weights = window_weights(BOUNDARY * parameter)
    values = subset_values(weights, read_masks(path, reserved_anchors(weights)))
    digits = set()
    for value in values:
        if value % LOW:
            raise ValueError("a witness changes a reserved lower digit")
        digit = value // LOW
        if digit in digits:
            raise ValueError("a witness repeats a final digit")
        digits.add(digit)
    if digits != set(range(PRIME)):
        raise ValueError("the witnesses miss a final digit")
    print(f"At N = {parameter} * 41^10 all 41 final digits occur with the first 16 digits zero.")


def verify_affine(path: Path) -> None:
    zero = window_weights(0)
    one = window_weights(BOUNDARY)
    indices = read_masks(path, reserved_anchors(zero))
    constants = subset_values(zero, indices)
    evaluated = subset_values(one, indices)
    points = []
    for constant, value in zip(constants, evaluated):
        delta_zero = (constant - constants[0]) % FULL
        delta_one = (value - evaluated[0]) % FULL
        if delta_zero % LOW or delta_one % LOW:
            raise ValueError("the masks do not have a common lower constant and derivative class")
        intercept = delta_zero // LOW
        slope = (delta_one // LOW - intercept) % PRIME
        points.append((intercept, slope))
    for parameter in range(PRIME):
        digits = {(a + parameter * b) % PRIME for a, b in points}
        if len(digits) != PRIME:
            raise ValueError(f"the affine family misses a final digit at u = {parameter}")
    print("The affine family covers all 41 final digits at each of the 41 parameter classes.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path, nargs="?", default=INPUT)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--affine", action="store_true", help="check a single affine family for all boundaries")
    mode.add_argument("--parameter", type=int, default=1, help="evaluate at N = u * 41^10")
    args = parser.parse_args()
    if args.affine:
        verify_affine(args.masks)
    else:
        verify_scalar(args.masks, args.parameter)


if __name__ == "__main__":
    main()
