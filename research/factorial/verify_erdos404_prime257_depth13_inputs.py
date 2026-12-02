#!/usr/bin/env python3
"""Evaluate the depth-thirteen factorial masks and verify the W1028 palette."""

import argparse
from array import array
from hashlib import sha256
import lzma
from math import prod
from pathlib import Path
from sys import byteorder

P = 257
W = 3*P
MODULUS = P**15
CUTOFF = P**11
ANCHOR_MASK = sum(1 << j for j in (4,9,43,115,143,165,199,211,234))
MIDDLE_ALLOWED = sum(1 << j for j in tuple(j for j in range(P) if not (ANCHOR_MASK >> j) & 1)[:224])


def weight(index, boundary, width=W, modulus=MODULUS):
    return prod(range(boundary-width+1,boundary-width+index+1)) % modulus


def mask_tables(sites):
    tables = []
    for first in range(0,P,8):
        local = sites[first:first+8] + [0]*max(0, first+8-P)
        data = [0]*256
        for mask in range(1,256):
            bit = mask & -mask
            data[mask] = data[mask ^ bit]+local[bit.bit_length()-1]
        tables.append(data)
    return tables


def coefficients(first):
    const = [weight(first+j,0) for j in range(P)]
    delta = [(weight(first+j,P**13)-a) % MODULUS for j,a in enumerate(const)]
    assert all(value % P**13 == 0 for value in delta)
    return const, [d//P**13 for d in delta]


def masks(path):
    opener = lzma.open if path.suffix=='.xz' else open
    with opener(path,'rb') as records:
        for line in records:
            digits = line.rstrip()
            assert len(digits)==65
            yield int(digits,16)


def write_dump(path,dump):
    assert dump.itemsize == 8
    if byteorder == 'big':
        dump.byteswap()
    data = dump.tobytes()
    path.write_bytes(data)
    print(len(dump)//2,sha256(data).hexdigest(),path)


def early(path, output):
    const, deriv = coefficients(0)
    a_table, b_table = mask_tables(const), mask_tables(deriv)
    dump = array('Q')
    for mask in masks(path):
        assert mask.bit_length() <= P and mask & ANCHOR_MASK == 0
        chunks = mask.to_bytes(33,'little')
        a = sum(table[byte] for table,byte in zip(a_table,chunks)) % MODULUS
        b = sum(table[byte] for table,byte in zip(b_table,chunks)) % P**2
        assert a % CUTOFF == 0
        dump.extend((a//CUTOFF,b))
    assert len(dump) == 2*2_008_871
    write_dump(output,dump)


def middle(path, output):
    const, deriv = coefficients(P)
    dump = array('Q')
    for mask in masks(path):
        assert mask & ~MIDDLE_ALLOWED == 0
        a = b = 0
        while mask:
            bit = mask & -mask
            index = bit.bit_length()-1
            a += const[index]
            b += deriv[index]
            mask ^= bit
        a %= MODULUS
        b %= P**2
        # These are outer W771 coefficients. The extra factor of p in the
        # derivative comes from embedding the local W514 mask in W771.
        assert a % CUTOFF == 0 and b % P == 0
        dump.extend((a//P**10,b//P))
    assert dump
    write_dump(output,dump)


def palette(path):
    const = [weight(j,0,4*P,P**13) for j in range(P)]
    a_table = mask_tables(const)
    support = set()
    for mask in masks(path):
        assert mask.bit_length() <= P and mask & ANCHOR_MASK == 0, 'Palette mask uses a reserved site'
        chunks = mask.to_bytes(33,'little')
        a = sum(table[byte] for table,byte in zip(a_table,chunks)) % P**13
        assert a % CUTOFF == 0
        support.add(a//CUTOFF)
    assert len(support) == P**2
    print(f'{len(support)} correction shifts modulo {P**2}')


def anchors():
    anchor_sites = [j for j in range(P) if (ANCHOR_MASK >> j)&1]
    for width, starts, bound in ((W,(0,P),P**2),(4*P,(0,),P)):
        support = {0}
        for first in starts:
            for site in anchor_sites:
                a = weight(first+site,0,width,bound)
                support |= {(x+a)%bound for x in support}
        assert len(support) == bound
    for width,index,valuation in ((W,2*P,2),(4*P,P,1)):
        value = weight(index,0,width,P**3)
        assert value%P**valuation == 0 and value%P**(valuation+1) != 0
    print('Verified ordinary anchor covers and suffix multiplier valuations')


def main(args):
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    if args.mode=='palette':
        palette(args.masks)
        anchors()
    else:
        assert args.output is not None
        decoder = early if args.mode=='early' else middle
        decoder(args.masks,args.output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Verify the exact W1028 depth-thirteen mask inputs')
    parser.add_argument('mode',choices=('early','middle','palette'))
    parser.add_argument('masks',type=Path)
    parser.add_argument('output',type=Path,nargs='?',help='affine point output for early and middle inputs')
    main(parser.parse_args())
