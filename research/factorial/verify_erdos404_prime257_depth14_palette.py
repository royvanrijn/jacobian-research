#!/usr/bin/env python3
"""Check the W1285 disjoint three-digit correction after the p^12 cutoff."""

import argparse
from array import array
from collections import defaultdict
from hashlib import sha256
from math import prod
from pathlib import Path
from sys import byteorder

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK, mask_tables, masks

P = 257
W = 5*P
CUTOFF = P**12
ORDER = P**3
FULL = P**15
ROW_ORDER = P**2


def coefficients(first, full):
    constants = [prod(range(1-W,first+j+1-W)) % full for j in range(P)]
    evaluated = [prod(range(P**14+1-W,P**14+first+j+1-W)) % full for j in range(P)]
    differences = [(b-a)%full for a,b in zip(constants,evaluated)]
    assert all(value%P**14==0 for value in differences)
    return constants,[value//P**14 for value in differences]


def embedded_points(path, first, full=FULL):
    constants, slopes = coefficients(first, full)
    constant_table, slope_table = mask_tables(constants), mask_tables(slopes)
    for mask in masks(path):
        assert mask.bit_length()<=P and mask&ANCHOR_MASK==0, 'Palette mask uses a reserved site'
        chunks = mask.to_bytes(33,'little')
        a = sum(table[byte] for table,byte in zip(constant_table,chunks)) % full
        b = sum(table[byte] for table,byte in zip(slope_table,chunks)) % (full // P**14)
        assert a%CUTOFF==0
        if first:
            assert b % P == 0
        yield a//CUTOFF,b


def rotate(bits,shift,all_bits):
    return ((bits<<shift)|(bits>>(ORDER-shift))) & all_bits


def emit_projected_lifts(early, late, output):
    # Two distinct lifts already modulo p^4 remain distinct at full precision.
    # This projected check depends on u modulo p^2, exactly as the primary.
    full = P**16
    parameters = (62639, 42160)
    output.mkdir(parents=True, exist_ok=True)
    for start, label, masks_path in ((0, "early", early), (P, "late", late)):
        shifts = [array("Q") for _ in parameters]
        for a, b in embedded_points(masks_path, start, full):
            if start == 0 and b % P != 219:
                continue
            for u, values in zip(parameters, shifts):
                values.append((a + P**2 * u * b) % P**4)
        for u, values in zip(parameters, shifts):
            assert values and values.itemsize == 8
            if byteorder == "big":
                values.byteswap()
            data = values.tobytes()
            (output / f"{label}_{u}.bin").write_bytes(data)
            print(f"{label} {u}: {len(values)} lifted shifts, SHA-256 {sha256(data).hexdigest()}")


def main(args):
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    if args.lift_directory is not None:
        emit_projected_lifts(args.early, args.late, args.lift_directory)
        return
    early = defaultdict(set)
    n = 0
    for a,b in embedded_points(args.early,0):
        early[b].add(a)
        n += 1
    print(f'{n} early masks in {len(early)} slope classes')
    late_bits = bytearray((ORDER+7)//8)
    n = 0
    for a,_ in embedded_points(args.late,P):
        late_bits[a//8]|=1<<(a%8)
        n += 1
    late = int.from_bytes(late_bits,'little')
    print(f'{n} late masks with {late.bit_count()} static projected values')
    all_bits=(1<<ORDER)-1
    all_rows=(1<<ROW_ORDER)-1
    bad_rows=all_rows
    for b in sorted(early,key=lambda b:(-len(early[b]),b)):
        combined=0
        for a in early[b]:
            combined|=rotate(late,a,all_bits)
        missing=all_bits^combined
        bad_for_slope=0
        high=missing
        while high:
            bad_for_slope|=high&all_rows
            high>>=ROW_ORDER
        bad_rows&=bad_for_slope
        print(f'Slope {b}, {len(early[b])} early values, {missing.bit_count()} point holes, {bad_rows.bit_count()} rows still unresolved')
        if not bad_rows:
            print(f'All {P**3} residues attained uniformly above the p^12 cutoff')
            return
    raise RuntimeError(f'{bad_rows.bit_count()} rows remained unresolved')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('early',type=Path)
    parser.add_argument('late',type=Path)
    parser.add_argument('--lift-directory', type=Path)
    main(parser.parse_args())
