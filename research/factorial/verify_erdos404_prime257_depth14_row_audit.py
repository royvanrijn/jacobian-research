#!/usr/bin/env python3
"""Audit sampled factorial masks and compare the complete first row."""

import argparse
from array import array
from hashlib import sha256
from math import prod
from pathlib import Path
from struct import unpack
from sys import byteorder

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK, MIDDLE_ALLOWED

P = 257


def coefficients(width,full,guard):
    modulus=P**full
    at_zero=[prod(range(1-width,j+1-width))%modulus for j in range(P)]
    actual=[prod(range(P**14+1-width,P**14+j+1-width))%modulus for j in range(P)]
    delta=[(b-a)%modulus for a,b in zip(at_zero,actual)]
    assert all(value%P**14==0 for value in delta)
    return at_zero,[value//P**14 for value in delta],modulus,P**guard


def check_samples(log,binary,middle):
    width,full,guard=(2*P,15,9) if middle else (3*P,16,10)
    allowed=MIDDLE_ALLOWED if middle else ((1<<P)-1)^ANCHOR_MASK
    at_zero,derivatives,modulus,cutoff=coefficients(width,full,guard)
    label='Middle sample ' if middle else 'Early sample '
    count=0
    for line in log.read_text().splitlines():
        if not line.startswith(label):
            continue
        index,a,b,hex_mask=line[len(label):].split()
        assert len(hex_mask)==65
        mask=int(hex_mask,16)
        assert mask&~allowed==0
        const=deriv=0
        while mask:
            site=mask&-mask
            offset=site.bit_length()-1
            const+=at_zero[offset]
            deriv+=derivatives[offset]
            mask^=site
        const%=modulus
        deriv%=P**(full-14)
        assert const%cutoff==0 and const//cutoff==int(a) and deriv==int(b)
        if binary is not None:
            binary.seek(16*(int(index)-1))
            assert unpack('<QQ',binary.read(16))==(int(a),int(b))
        count+=1
    assert count>100
    return count


def main(args):
    low=check_samples(args.early_log,None,False)
    with args.middle_points.open('rb') as binary:
        high=check_samples(args.middle_log,binary,True)
    print(f'{low} early and {high} middle sampled masks match direct factorial products')
    canonical=array('Q')
    canonical.frombytes(args.first_row.read_bytes())
    if byteorder=='big':
        canonical.byteswap()
    canonical=array('Q',sorted(canonical))
    if byteorder=='big':
        canonical.byteswap()
    data=canonical.tobytes()
    assert args.exact_ranks.read_bytes()==data
    print(f'Row zero agrees as a full multiset across {len(canonical)} pairs, SHA-256 {sha256(data).hexdigest()}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    parser=argparse.ArgumentParser()
    parser.add_argument('early_log',type=Path)
    parser.add_argument('middle_log',type=Path)
    parser.add_argument('middle_points',type=Path)
    parser.add_argument('first_row',type=Path)
    parser.add_argument('exact_ranks',type=Path)
    main(parser.parse_args())
