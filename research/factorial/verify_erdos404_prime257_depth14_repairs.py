#!/usr/bin/env python3
"""Verify actual factorial masks for the two exceptional affine targets."""

import argparse
import csv
from pathlib import Path

from verify_erdos404_prime257_depth14_points import ANCHOR_MASK, MIDDLE_ALLOWED, FULL, GUARD, P, coefficients

FIELDS=('row','u','target','early_mask','middle_mask')


def affine(mask_text,first):
    assert len(mask_text)==65
    mask=int(mask_text,16)
    allowed=MIDDLE_ALLOWED if first else ((1 << P)-1)^ANCHOR_MASK
    assert mask&~allowed==0
    constants,derivatives=coefficients(first)
    a=b=0
    while mask:
        bit=mask & -mask
        offset=bit.bit_length()-1
        a+=constants[offset]
        b+=derivatives[offset]
        mask^=bit
    a%=FULL
    b%=P**2
    assert a%GUARD==0
    if first:
        assert b%P==0
    return a//GUARD,b


def main(args):
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    with args.repairs.open(newline='') as source:
        reader=csv.reader(source,delimiter='\t')
        assert tuple(next(reader))==FIELDS
        repairs=list(reader)
    assert len(repairs)==2
    ranks=[]
    for row_text,u_text,target_text,early,middle in repairs:
        row,u,target=map(int,(row_text,u_text,target_text))
        assert 0<=row<P and 0<=u<P**2 and 0<=target<P**2
        a,b=affine(early,0)
        c,d=affine(middle,P)
        total=(a+c)%P**6
        assert total%P**3==0
        quotient=total//P**3
        assert quotient%P==row
        intercept=quotient//P
        slope=(b+d)%P**2
        assert (intercept+u*slope)%P**2==target
        ranks.append((row,intercept*P**2+slope))
        print(f'Row {row}, parameter {u}, target {target} verified at ({intercept}, {slope})')
    ranks.sort()
    assert ranks[0][0]!=ranks[1][0]
    args.ranks.write_text(''.join(f'{row} {rank}\n' for row,rank in ranks))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('repairs',type=Path)
    parser.add_argument('ranks',type=Path)
    main(parser.parse_args())
