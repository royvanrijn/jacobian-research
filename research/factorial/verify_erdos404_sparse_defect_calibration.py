#!/usr/bin/env python3
"""Replay nearly complete palettes and difference repairs at prime 257."""

import argparse
from collections import defaultdict
from pathlib import Path
from struct import Struct


P = 257
MIDDLE = P**2
PACKED_RADIX = P**4
RECORD = Struct("<III")
PREFIX_LENGTH = 220_000


def read_ranks(path, count=None):
    with path.open("rb") as source:
        if count is None:
            data = source.read()
        else:
            data = source.read(RECORD.size * count)
            if len(data) != RECORD.size * count:
                raise ValueError(f"{path} has fewer than {count} packed masks")
    for low, high, limb_bits in RECORD.iter_unpack(data):
        low += (limb_bits & 1) << 32
        high += (limb_bits >> 1) << 32
        if limb_bits > 3 or max(low, high) >= PACKED_RADIX:
            raise ValueError(f"invalid packed rank in {path}")
        yield low + PACKED_RADIX * high


def buckets(ranks):
    by_middle = defaultdict(set)
    for rank in ranks:
        high, middle = divmod(rank % PACKED_RADIX, MIDDLE)
        by_middle[middle].add(high)
    return by_middle


def palette_holes(early, middle, prefix_length):
    left = buckets(read_ranks(early, prefix_length))
    right = buckets(read_ranks(middle, prefix_length))
    support = bytearray(MIDDLE)
    for label, top in left.items():
        carry = int(label != 0)
        others = right.get(-label % MIDDLE, ())
        for a in top:
            for b in others:
                support[(a + b + carry) % MIDDLE] = 1
    return [value for value, seen in enumerate(support) if not seen]


def doubled_differences(values, middle):
    order = middle * P
    projected = {value % order for value in values}
    first = {}
    doubled = set()
    for a in projected:
        for b in projected:
            difference = (a - b) % order
            label = difference % middle
            if difference != first.setdefault(label, difference):
                doubled.add(label)
    return len(projected), len({value % middle for value in projected}), len(first), doubled


def cyclic_square(counts):
    """Use packed exact integer multiplication to square a cyclic count law."""
    modulus = len(counts)
    total = sum(counts) ** 2
    width = max(1, (total.bit_length() + 7) // 8)
    packed = int.from_bytes(b"".join(n.to_bytes(width, "little") for n in counts), "little")
    # Each coefficient is at most total, strictly below the packing base.
    raw = (packed * packed).to_bytes((2 * modulus - 1) * width, "little")
    result = [0] * modulus
    for j in range(2 * modulus - 1):
        result[j % modulus] += int.from_bytes(raw[j * width:(j + 1) * width], "little")
    if sum(result) != total:
        raise ValueError("incorrect mass after cyclic squaring")
    return result


def pairwise_fibre_cap(holes):
    differences = {(a - b) % MIDDLE for a in holes for b in holes}
    spectrum_input = [int(x not in differences) for x in range(MIDDLE)]
    degree = sum(spectrum_input)
    convolution = spectrum_input
    for _ in range(5):
        convolution = cyclic_square(convolution)
    # Nonprincipal spectral moment of order 64, by Parseval.
    mass = MIDDLE * sum(n * n for n in convolution) - degree**64
    if degree != 35_288 or not 949**64 < mass <= 950**64:
        raise ValueError("unexpected exact spectrum bound for pairwise defect test")
    cap = MIDDLE * 950 // (degree + 950)
    if cap != 1731:
        raise ValueError("unexpected pairwise fine-fibre cap")
    return degree, cap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("early_tile_zero", type=Path)
    parser.add_argument("middle_stream", type=Path)
    parser.add_argument("mixed_shifts", type=Path)
    args = parser.parse_args()
    holes = palette_holes(args.early_tile_zero, args.middle_stream, PREFIX_LENGTH)
    if holes != [10803]:
        raise ValueError(f"unexpected palette holes: {holes}")
    print(f"Two {PREFIX_LENGTH:,}-record prefixes leave one palette hole: {holes[0]}")

    values = set(read_ranks(args.mixed_shifts))
    if len(values) != 387:
        raise ValueError(f"expected 387 mixed shifts, found {len(values)}")
    residues = {value % PACKED_RADIX for value in values}
    repair = 2_725_474_746, 2_930_358_744
    if not set(repair) <= residues or (repair[1] - repair[0]) % MIDDLE:
        raise ValueError("the mixed catalogue lacks the legal 204-hole repair pair")
    shift = (repair[1] - repair[0]) // MIDDLE
    finer_holes = set(palette_holes(args.early_tile_zero, args.middle_stream, 158_538))
    if len(finer_holes) != 204 or len({hole % P for hole in finer_holes}) != 145:
        raise ValueError("unexpected short-prefix palette hole profile")
    if finer_holes & {(hole + shift) % MIDDLE for hole in finer_holes}:
        raise ValueError("the repair leaves a common hole")
    previous_holes = set(palette_holes(args.early_tile_zero, args.middle_stream, 158_537))
    if 36_583 not in previous_holes & {(hole + shift) % MIDDLE for hole in previous_holes}:
        raise ValueError("the shorter-prefix negative control did not reproduce")
    print(f"Two 158,538-record prefixes leave 204 holes, all repaired by shift {shift}")
    degree, cap = pairwise_fibre_cap(finer_holes)
    print(f"For these 204 holes the {degree:,} forbidden differences give pairwise fibre cap {cap:,}.")

    expected = [(386, 183, 257, 257, True), (387, 386, 59191, 43277, True),
                (387, 387, 148731, 648, False), (387, 387, 149379, 4, False),
                (387, 387, 149383, 0, False), (387, 387, 149383, 0, False),
                (387, 387, 149383, 0, False)]
    for exponent, target in enumerate(expected, 1):
        points, labels, differences, doubled = doubled_differences(values, P**exponent)
        result = points, labels, differences, len(doubled), 0 in doubled
        if result != target:
            raise ValueError(f"unexpected difference profile at p^{exponent}: {result}")
        print(f"p^{exponent}: points, labels, differences, doubled, doubled zero = {result}")
        if exponent == 3:
            clique = (0, 7_741_445, 2_031_104)
            if any((a - b) % P**exponent not in doubled for a in clique for b in clique if a != b):
                raise ValueError("the doubled directions miss a difference of the three middle labels")
        if exponent == 4 and not any(value % P for value in doubled):
            raise ValueError("the doubled directions contain no unit")

    witnesses = defaultdict(set)
    for value in sorted(values):
        witnesses[value % MIDDLE].add(value % (P * MIDDLE))
    for label, shifts in sorted(witnesses.items()):
        if len(shifts) >= 2:
            a, b = sorted(shifts)[:2]
            print(f"Repair witnesses: {a} and {b} modulo p^3, middle label {label}")
            return
    raise ValueError("no mixed pair gives doubled zero")


if __name__ == "__main__":
    main()
