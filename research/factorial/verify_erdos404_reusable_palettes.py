#!/usr/bin/env python3
"""Verify fixed projected correction palettes and their depth-twelve archive compatibility."""

import lzma
from pathlib import Path


PRIME = 41
WIDTH = 3 * PRIME
SPAN = 2 * PRIME
ANCHORS = (0, 2, 3, 4, 5, 10)
RESERVED = sum(1 << (layer * PRIME + offset) for layer in (0, 1) for offset in ANCHORS)
LOW = PRIME**8
MASK_FILE = Path(__file__).with_name("erdos404_reusable_palettes.txt")
LATE_ARCHIVE = Path(__file__).with_name("erdos404_prime41_size9_witnesses.txt.xz")


def parse_mask(line: str) -> int:
    if len(line) != 21 or any(ch not in "0123456789abcdef" for ch in line):
        raise ValueError("invalid hexadecimal mask")
    mask = int(line, 16)
    if mask >> SPAN or mask & RESERVED:
        raise ValueError("mask reaches a reserved site")
    return mask


def specialized_weights(modulus: int) -> list[int]:
    weights = [1]
    for j in range(1, SPAN):
        weights.append(weights[-1] * (j - WIDTH) % modulus)
    return weights


def residue(mask: int, weights: list[int], modulus: int) -> int:
    result = 0
    while mask:
        bit = mask & -mask
        result += weights[bit.bit_length() - 1]
        mask -= bit
    return result % modulus


def verify_palette(masks: list[int], digits: int, sites: int) -> int:
    order = PRIME**digits
    modulus = LOW * order
    weights = specialized_weights(modulus)
    footprint = 0
    for wanted, mask in enumerate(masks):
        if residue(mask, weights, modulus) != LOW * wanted:
            raise ValueError("incorrect projected correction residue")
        footprint |= mask
    if len(masks) != order or footprint.bit_count() != sites:
        raise ValueError("incorrect palette length or number of sites")
    print(f"{sites} sites give all {order} projected shifts above the eight-digit cutoff.")
    return footprint


def verify_switches(masks: list[int], sites: int, choices: int) -> int:
    modulus = LOW * PRIME
    weights = specialized_weights(modulus)
    footprint = 0
    upper = {0}
    for positive, negative in zip(masks[::2], masks[1::2], strict=True):
        used = positive | negative
        if positive & negative or footprint & used:
            raise ValueError("signed switch choices overlap another choice or switch")
        footprint |= used
        difference = (residue(positive, weights, modulus) - residue(negative, weights, modulus)) % modulus
        if difference == 0 or difference % LOW:
            raise ValueError("signed switch does not give a new projected digit at fixed lower residue")
        step = difference // LOW
        upper |= {(x + step) % PRIME for x in upper}
    if footprint.bit_count() != sites or len(upper) != choices:
        raise ValueError("incorrect signed switch footprint or projected support size")
    count = len(masks) // 2
    print(f"{count} disjoint {'switch' if count == 1 else 'switches'} on {sites} sites give {choices} projected choices.")
    return footprint


def verify_archive_compatibility(footprints: list[int]) -> None:
    survivors = [0] * len(footprints)
    count = 0
    with lzma.open(LATE_ARCHIVE, "rt", encoding="ascii") as archive:
        for count, line in enumerate(archive, start=1):
            mask = parse_mask(line.rstrip("\n"))
            for i, footprint in enumerate(footprints):
                survivors[i] += (mask & footprint) == 0
    if count != 550_455 or survivors != [1, 1, 260, 1, 1]:
        raise ValueError("incorrect counts of old masks avoiding the correction sites")

    upper_order = PRIME**6
    options = (PRIME, PRIME**2, 2, 4, 8)
    for footprint, masks, choices in zip(footprints, survivors, options, strict=True):
        bound = 7_269 * 37 * masks * choices
        if bound >= upper_order:
            raise ValueError("archive trimming does not yield the stated depth-twelve obstruction")
        print(f"Reserving {footprint.bit_count()} sites leaves {masks} old "
              f"{'mask' if masks == 1 else 'masks'} and at most {bound} menu sums.")


def main() -> None:
    masks = [parse_mask(line) for line in MASK_FILE.read_text(encoding="ascii").splitlines()]
    palette_end = PRIME + PRIME**2
    if len(masks) != palette_end + 8:
        raise ValueError("incorrect certificate size")
    one_digit = verify_palette(masks[:PRIME], 1, 50)
    two_digits = verify_palette(masks[PRIME:palette_end], 2, 57)
    signed = masks[palette_end:]
    one_switch = verify_switches(signed[:2], 11, 2)
    two_switches = verify_switches(signed[4:], 26, 4)
    three_switches = verify_switches(signed[2:], 41, 8)
    verify_archive_compatibility([one_digit, two_digits, one_switch, two_switches, three_switches])


if __name__ == "__main__":
    main()
