#!/usr/bin/env python3
"""Verify W771 depth-fourteen mask guards and coefficient arithmetic."""

import argparse
from array import array
from hashlib import sha256
from math import prod
from pathlib import Path
from sys import byteorder

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK, MIDDLE_ALLOWED, mask_tables, masks

P = 257
W = 3*P
FULL = P**16
GUARD = P**10


def coefficients(first):
    constants = [prod(range(1-W,first+j+1-W)) % FULL for j in range(P)]
    evaluated = [prod(range(P**14+1-W,P**14+first+j+1-W)) % FULL for j in range(P)]
    differences = [(b-a)%FULL for a,b in zip(constants,evaluated)]
    assert all(value%P**14==0 for value in differences)
    return constants,[value//P**14 for value in differences]


def main(args):
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    first = P if args.middle else 0
    allowed = MIDDLE_ALLOWED if args.middle else ((1 << P)-1)^ANCHOR_MASK
    constants, slopes = coefficients(first)
    constant_table, slope_table = mask_tables(constants), mask_tables(slopes)
    output = array('Q')
    for mask in masks(args.masks):
        assert mask & ~allowed == 0
        chunks = mask.to_bytes(33,'little')
        a = sum(table[byte] for table,byte in zip(constant_table,chunks)) % FULL
        b = sum(table[byte] for table,byte in zip(slope_table,chunks)) % P**2
        assert a%GUARD==0
        if args.middle:
            assert b%P==0
        output.extend((a//GUARD,b))
    assert output and output.itemsize==8
    if byteorder=='big':
        output.byteswap()
    binary = output.tobytes()
    args.points.write_bytes(binary)
    print(f'{len(output)//2} points SHA-256 {sha256(binary).hexdigest()}')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('masks',type=Path)
    parser.add_argument('points',type=Path)
    parser.add_argument('--middle',action='store_true')
    main(parser.parse_args())
