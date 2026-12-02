#!/usr/bin/env python3
"""Check the W771 exceptional coordinates by direct products and integer bitsets."""

import argparse
from array import array
import csv
from hashlib import sha256
import lzma
from math import prod
from pathlib import Path
from sys import byteorder

PRIME = 257
WIDTH = 3*PRIME
MODULUS = PRIME**14
EARLY_DIVISOR = PRIME**11
MIDDLE_DIVISOR = PRIME**10
UPPER_ORDER = PRIME**3
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
ANCHOR_MASK = sum(1 << j for j in ANCHORS)
MIDDLE_SITES = tuple(j for j in range(PRIME) if j not in ANCHORS)[:224]
MIDDLE_ALLOWED = sum(1 << j for j in MIDDLE_SITES)
SOURCE = Path(__file__).resolve().parent
COORDINATE_FIELDS = ('u', 'projected_digit', 'quotient', 'high_target', 'repair_shift', 'early_partner')


def weight(index, boundary):
    return prod(range(boundary-WIDTH+1, boundary-WIDTH+index+1)) % MODULUS


def coefficients(first):
    constants = [weight(first+j, 0) for j in range(PRIME)]
    differences = [(weight(first+j, PRIME**12)-a) % MODULUS for j, a in enumerate(constants)]
    assert all(value % PRIME**12 == 0 for value in differences)
    return constants, [value//PRIME**12 for value in differences]


def mask_tables(sites):
    tables = []
    for first in range(0, PRIME, 8):
        values = sites[first:first+8] + [0]*max(0, first+8-PRIME)
        data = [0]*256
        for mask in range(1, 256):
            bit = mask & -mask
            data[mask] = data[mask ^ bit]+values[bit.bit_length()-1]
        tables.append(data)
    return tables


def checked_early(path):
    constants, slopes = coefficients(0)
    sums = mask_tables(constants)
    derivatives = mask_tables(slopes)
    intercepts, slopes = array('I'), array('I')
    with path.open('rb') as masks:
        for line in masks:
            digits = line.rstrip()
            assert len(digits) == 65
            mask = int(digits, 16)
            assert mask.bit_length() <= PRIME and mask & ANCHOR_MASK == 0
            little_endian = mask.to_bytes(33, 'little')
            total = sum(table[byte] for table, byte in zip(sums, little_endian)) % MODULUS
            assert total % EARLY_DIVISOR == 0
            intercepts.append(total//EARLY_DIVISOR)
            slopes.append(sum(table[byte] for table, byte in zip(derivatives, little_endian)) % PRIME**2)
    return intercepts, slopes


def checked_middle(records):
    constants, derivatives = coefficients(PRIME)
    values = set()
    for line in records:
        digits = line.strip()
        assert len(digits) == 65
        mask = int(digits, 16)
        assert mask & ~MIDDLE_ALLOWED == 0
        a = b = 0
        while mask:
            bit = mask & -mask
            index = bit.bit_length()-1
            a += constants[index]
            b += derivatives[index]
            mask ^= bit
        assert a % MIDDLE_DIVISOR == 0 and b % PRIME**2 == 0
        target = (a % MODULUS)//MIDDLE_DIVISOR
        assert target not in values
        values.add(target)
    return values


def projected_menus(values):
    menus = [[] for _ in range(PRIME)]
    for value in sorted(values):
        quotient, projected = divmod(value, PRIME)
        menus[projected].append(quotient)
    return menus


def early_support(parameter, intercepts, slopes):
    bitset = bytearray((UPPER_ORDER+7)//8)
    multiplier = PRIME*parameter
    for a, b in zip(intercepts, slopes):
        residue = (a+multiplier*b) % UPPER_ORDER
        bitset[residue//8] |= 1 << (residue % 8)
    return int.from_bytes(bitset, 'little')


def rotate(bitset, shift, all_bits):
    return ((bitset << shift) | (bitset >> (UPPER_ORDER-shift))) & all_bits


def point_dump_digest(intercepts, slopes, menus):
    values = array('I', [0])
    pairs = sorted(set((a << 17) | b for a, b in zip(intercepts, slopes)))
    values[0] = len(pairs)
    for pair in pairs:
        values.extend((pair >> 17, pair & ((1 << 17)-1)))
    for menu in menus:
        values.append(len(menu))
        values.extend(menu)
    assert values.itemsize == 4
    if byteorder == 'big':
        values.byteswap()
    return sha256(values).hexdigest()


def verify_anchors():
    anchors = [weight(first+offset, 0) % PRIME**2 for first in (0, PRIME) for offset in ANCHORS]
    cover = {0}
    for a in anchors:
        cover |= {(x+a) % PRIME**2 for x in cover}
    assert len(cover) == PRIME**2
    for boundary in (0, PRIME**12):
        suffix_multiplier = weight(2*PRIME, boundary)
        assert suffix_multiplier % PRIME**2 == 0 and suffix_multiplier % PRIME**3 != 0


def verify_coordinates(intercepts, slopes, old_menus, additions):
    path = SOURCE/'erdos404_prime257_width771_depth12_holes.tsv'
    with path.open(newline='') as source:
        reader = csv.reader(source, delimiter='\t')
        assert tuple(next(reader)) == COORDINATE_FIELDS
        cases = [tuple(map(int, row)) for row in reader]
    assert len(cases) == len({row[0] for row in cases}) == 20
    all_bits = (1 << UPPER_ORDER)-1
    for parameter, digit, quotient, target, repair, partner in cases:
        assert 0 <= parameter < PRIME**2 and 0 <= digit < PRIME and 0 <= quotient < UPPER_ORDER
        assert target == digit+PRIME*quotient
        support = early_support(parameter, intercepts, slopes)
        old_support = 0
        for shift in old_menus[digit]:
            old_support |= rotate(support, shift, all_bits)
        assert all_bits ^ old_support == 1 << quotient
        assert repair in additions[digit] and 0 <= partner < UPPER_ORDER
        assert (repair+partner) % UPPER_ORDER == quotient and (support >> partner) & 1
        print(f'u={parameter} target={target}: unique hole in projected row {digit}, repaired')
    return len(cases)


def main(args):
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    verify_anchors()
    with lzma.open(SOURCE/'erdos404_prime257_width514_depth10_masks.txt.xz', 'rt') as archive:
        old = checked_middle(archive)
    with (SOURCE/'erdos404_prime257_width771_depth12_repairs.txt').open() as repairs:
        new = checked_middle(repairs)
    assert len(old) == PRIME**2 and len(new) == 20 and not (old & new)
    old_menus = projected_menus(old)
    additions = projected_menus(new)
    assert all(len(menu) == PRIME for menu in old_menus)
    print(f'Checked {len(old)} original middle masks and {len(new)} additions', flush=True)

    intercepts, slopes = checked_early(args.early)
    assert len(intercepts) == 2_008_871
    print(f'Checked all {len(intercepts)} early masks', flush=True)
    digest = point_dump_digest(intercepts, slopes, projected_menus(old | new))
    if args.points is not None:
        assert digest == sha256(args.points.read_bytes()).hexdigest()
    print(f'Augmented affine point dump SHA-256 {digest}', flush=True)
    count = verify_coordinates(intercepts, slopes, old_menus, additions)
    print(f'{count} exceptional coordinates and repairs verified')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('early', type=Path, help='hexadecimal masks from the W771 catalogue generator')
    parser.add_argument('--points', type=Path, help='augmented binary point dump from the depth-twelve C++ checker')
    main(parser.parse_args())
