#!/usr/bin/env python3
"""Evaluate the retained W1285 palettes at N=257^15."""

import argparse
from array import array
from hashlib import sha256
from math import prod
from pathlib import Path
from sys import byteorder

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK, mask_tables, masks

P = 257
W = 5*P
N = P**15
MODULUS = P**19
CUTOFF = P**12


def coefficients(first):
    actual=[prod(range(N-W+1,N-W+first+j+1))%MODULUS for j in range(P)]
    zero=[prod(range(1-W,first+j+1-W))%MODULUS for j in range(P)]
    delta=[(b-a)%MODULUS for a,b in zip(zero,actual)]
    assert all(value%P**15==0 for value in delta)
    return actual,[(value//P**15)%P for value in delta]


def decode(path,output,first):
    const,deriv=coefficients(first)
    at=mask_tables(const)
    bt=mask_tables(deriv)
    data=array('Q')
    for mask in masks(path):
        assert mask.bit_length()<=P and mask&ANCHOR_MASK==0
        chunks=mask.to_bytes(33,'little')
        a=sum(table[byte] for table,byte in zip(at,chunks))%MODULUS
        b=sum(table[byte] for table,byte in zip(bt,chunks))%P
        assert a%CUTOFF==0
        if first:
            assert b==0
        data.extend((a//CUTOFF,b))
    if byteorder=='big':
        data.byteswap()
    payload=data.tobytes()
    output.write_bytes(payload)
    print(len(data)//2,sha256(payload).hexdigest(),output)


def main(args):
    decode(args.early,args.prefix.with_name(args.prefix.name+'_low.bin'),0)
    decode(args.late,args.prefix.with_name(args.prefix.name+'_late.bin'),P)
    multiplier=prod(range(N-W+1,N-W+2*P+1))%P**6
    assert multiplier%P**2==0 and multiplier%P**3!=0
    unit=multiplier//P**2
    inverse=pow(unit,-1,P**4)
    print('Embedding unit',unit,'inverse',inverse)
    args.prefix.with_name(args.prefix.name+'_unit.txt').write_text(f'{inverse}\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('early',type=Path)
    parser.add_argument('late',type=Path)
    parser.add_argument('prefix',type=Path,help='prefix for the two point files and inverse-unit file')
    main(parser.parse_args())
