#!/usr/bin/env python3
"""Replay the disjoint two-layer palette with guard p^14 before N."""

import argparse
import lzma
from pathlib import Path


P = 257
WIDTH = 7 * P
MODULUS = P**16
OLD_GUARD = P**12
GUARD = P**14
LABELS = P**2
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}
OLD_BANK = "erdos404_prime257_width1799_earlier_palette_masks.txt.xz"
PROMOTED_BANK = "erdos404_prime257_width1799_promoted_palette_masks.txt.xz"
LATE_SHIFTS = "erdos404_prime257_width1799_promotion_late_shifts.txt"


def factorial_weights(boundary):
    weights = [1]
    for j in range(1, 4 * P):
        weights.append(weights[-1] * (boundary - WIDTH + j) % MODULUS)
    return weights


def lookup_tables(weights):
    result = []
    for low in range(0, len(weights), 8):
        table = [0]
        for weight in weights[low:low + 8]:
            table.extend([value + weight for value in table])
        result.append(table)
    return result


def mask_value(mask, tables):
    assert 0 <= mask < 1 << P
    assert all(mask >> site & 1 == 0 for site in ANCHORS)
    total = 0
    for table in tables:
        if not mask:
            break
        total += table[mask & 255]
        mask >>= 8
    return total % MODULUS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--residues", action="store_true",
                        help="emit verified residues for the alternative-class counter")
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    weights = factorial_weights(0)
    assert weights == factorial_weights(P**16)
    assert weights[P] % P == 0 and weights[P] % LABELS != 0
    first = lookup_tables(weights[:P])
    second = lookup_tables(weights[P:2 * P])

    prior = {}
    with lzma.open(directory / OLD_BANK, "rt", encoding="ascii") as source:
        for line in source:
            label_text, mask_text = line.split()
            label = int(label_text)
            value = mask_value(int(mask_text, 16), first)
            assert label not in prior
            assert value % OLD_GUARD == 0 and value // OLD_GUARD % LABELS == label
            prior[label] = value
    assert len(prior) == 65_943

    seen = set()
    second_residues = set()
    with lzma.open(directory / PROMOTED_BANK, "rt", encoding="ascii") as source:
        for line in source:
            result_text, old_label_text, mask_text = line.split()
            result, old_label = int(result_text), int(old_label_text)
            assert 0 <= result < LABELS and result not in seen
            value = mask_value(int(mask_text, 16), second)
            assert value % OLD_GUARD == 0
            quotient = value // OLD_GUARD
            assert quotient not in second_residues
            second_residues.add(quotient)
            assert (prior[old_label] + value) % MODULUS == GUARD * result
            seen.add(result)
    assert len(seen) == LABELS
    late = lookup_tables(weights[3 * P:])
    shifts = []
    with (directory / LATE_SHIFTS).open(encoding="ascii") as source:
        for line in source:
            shift_text, mask_text = line.split()
            shift = int(shift_text)
            assert 0 <= shift < LABELS
            assert mask_value(int(mask_text, 16), late) == GUARD * shift
            shifts.append(shift)
    assert len(shifts) == len(set(shifts)) == 22

    if args.residues:
        for label in range(LABELS):
            print(prior[label] // OLD_GUARD if label in prior else LABELS**2)
        for value in sorted(second_residues, key=lambda x: x % LABELS):
            print(value)
        for shift in shifts:
            print(shift)
    else:
        print(f"verified {len(seen)} disjoint two-layer pairs modulo 257^16")


if __name__ == "__main__":
    main()
