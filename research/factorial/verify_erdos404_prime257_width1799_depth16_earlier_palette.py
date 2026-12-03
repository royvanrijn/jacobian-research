#!/usr/bin/env python3
"""Verify the earlier palette, its repair, and an isolated full-precision switch."""

import argparse
from hashlib import sha256
import lzma
from pathlib import Path

from verify_erdos404_prime257_depth13_inputs import mask_tables


P = 257
WIDTH = 7 * P
GUARD = P**12
ORDER = P**2
MODULUS = GUARD * ORDER
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
ANCHOR_MASK = sum(1 << j for j in ANCHORS)
AUXILIARY = Path(__file__).with_name("erdos404_prime257_depth16_mixed_auxiliary_masks.txt")
PALETTE = Path(__file__).with_name("erdos404_prime257_width1799_earlier_palette_masks.txt.xz")
PAIR_LINES = (153, 121)
SIGNED_SWITCH = (
    "100cb48108c22111040a202005630302210c340c02830044031c5000103203d0c",
    "03510102202d0842c34010904088700102a30000ed10c40958c184608d0020000",
)
SWITCH_ROOT = 103_447_163_968_772
SWITCH_SLOPE = 129_215_844_579_380


def products(boundary, modulus=MODULUS):
    weights = [1]
    for j in range(1, 2 * P):
        weights.append(weights[-1] * (boundary - WIDTH + j) % modulus)
    return weights


def parse_mask(text):
    mask = int(text, 16)
    if len(text) != 65 or mask < 0 or mask >> P or mask & ANCHOR_MASK:
        raise ValueError("mask overlaps a reserved site")
    return mask


def mask_value(mask, weights):
    return sum(weight for j, weight in enumerate(weights) if mask >> j & 1)


def check_anchors(weights):
    for layer, divisor in enumerate((1, P)):
        base = layer * P
        if weights[base] % divisor or weights[base] // divisor % P == 0:
            raise ValueError("incorrect ordinary layer valuation")
        covered = {0}
        for offset in ANCHORS:
            weight = weights[base+offset]
            if weight % divisor:
                raise ValueError("anchor has insufficient valuation")
            digit = weight // divisor % P
            covered |= {(current + digit) % P for current in covered}
        if len(covered) != P:
            raise ValueError("ordinary anchors miss a digit")


def check_palette(data, weights):
    tables = mask_tables(weights[:P])
    seen = set()
    previous = -1
    for line in data.splitlines():
        value_text, mask_text = line.split()
        value, mask = int(value_text), parse_mask(mask_text)
        if not previous < value < ORDER:
            raise ValueError("shift ranks must be distinct and increasing")
        chunks = mask.to_bytes(33, "little")
        actual = sum(table[byte] for table, byte in zip(tables, chunks, strict=True))
        if actual % MODULUS != GUARD * value:
            raise ValueError(f"literal factorial replay failed at shift {value}")
        previous = value
        seen.add(value)
    holes = set(range(ORDER)) - seen
    if len(holes) != 106 or any((z + 1) % ORDER in holes for z in holes):
        raise ValueError("unexpected palette defects")
    return holes


def check_repair(holes, weights):
    archive = AUXILIARY.read_text().splitlines()
    masks = [parse_mask(archive[line-1]) for line in PAIR_LINES]
    residues = [mask_value(mask, weights[P:]) % MODULUS for mask in masks]
    low = residues[0] % GUARD
    if low != residues[1] % GUARD or low % P**11:
        raise ValueError("the repair choices have different low classes")
    shift = (residues[0] - residues[1]) % MODULUS // GUARD
    if shift != 245 or any((z + shift) % ORDER in holes for z in holes):
        raise ValueError("the archived pair does not repair the palette")
    return low, shift


def check_full_switch():
    first, second = map(parse_mask, SIGNED_SWITCH)
    if first & second:
        raise ValueError("the two switch masks share sites")
    modulus, boundary_scale = P**22, P**16
    constants = products(0, modulus)[:P]
    derivatives = [0]
    for j in range(1, P):
        derivatives.append((derivatives[-1] * (j-WIDTH) + constants[j-1]) % modulus)
    a = mask_value(first, constants) - mask_value(second, constants)
    b = mask_value(first, derivatives) - mask_value(second, derivatives)
    if (a + boundary_scale * SWITCH_SLOPE * SWITCH_ROOT) % modulus:
        raise ValueError("incorrect constant coefficient")
    if b % P**6 != SWITCH_SLOPE or SWITCH_SLOPE % P == 0 or SWITCH_ROOT % P == 0:
        raise ValueError("incorrect affine slope or boundary valuation")

    # Terms of degree at least two vanish modulo p^22 at N=p^16*u.
    # Both middle guards are checked on their corresponding progressions.
    for guard_exponent in (20, 21):
        guard = P**guard_exponent
        parameter_order = P**(guard_exponent-16)
        u = SWITCH_ROOT % parameter_order
        excluded = SWITCH_ROOT % (P * parameter_order)
        weights = products(boundary_scale * u, modulus)[:P]
        x, y = mask_value(first, weights) % modulus, mask_value(second, weights) % modulus
        difference = (x - y) % modulus
        if (difference - boundary_scale * SWITCH_SLOPE * (u-SWITCH_ROOT)) % modulus:
            raise ValueError("literal factorial products disagree with affine coefficients")
        if x % guard != y % guard or difference % (P * guard) == 0:
            raise ValueError("choices fail the prescribed middle guard or fine shift")
        print(f"Guard p^{guard_exponent}: u = {u} mod p^{guard_exponent-16}, "
              f"excluding {excluded} mod p^{guard_exponent-15}.")
        print(f"  At u={u}, common class {x % guard}, upper difference {difference // guard}.")


def main(path):
    data = path.read_bytes()
    if path.suffix == ".xz":
        data = lzma.decompress(data)
    weights = products(0)
    if products(P**16) != weights:
        raise ValueError("weights changed under a depth-sixteen boundary")
    check_anchors(weights)
    holes = check_palette(data, weights)
    low, shift = check_repair(holes, weights)
    print(f"Verified both ordinary anchor sets and {ORDER-len(holes):,} physical palette masks.")
    print(f"The {len(holes)} omitted shifts have disjoint translates by 1 and {shift}.")
    print(f"Archived layer-1 masks {PAIR_LINES} give shift {shift} above common class {low}.")
    print("Palette SHA-256", sha256(data).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path, nargs="?", default=PALETTE,
                        help="generated palette, compressed or plain text")
    parser.add_argument("--switch-only", action="store_true", help="check only the full-precision switch")
    args = parser.parse_args()
    if not args.switch_only:
        main(args.masks)
    check_full_switch()
