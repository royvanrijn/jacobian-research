#!/usr/bin/env python3
"""Check sampled depth-fifteen interval-join masks by direct products."""

import argparse
from math import prod
from pathlib import Path
from struct import unpack

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK, MIDDLE_ALLOWED

P = 257


def check(log,middle_points=None):
    middle=middle_points is not None
    width,full,guard=(2*P,16,9) if middle else (3*P,17,10)
    allowed=MIDDLE_ALLOWED if middle else ((1<<P)-1)^ANCHOR_MASK
    modulus=P**full
    cutoff=P**guard
    zero=[prod(range(1-width,j+1-width))%modulus for j in range(P)]
    actual=[prod(range(P**15+1-width,P**15+j+1-width))%modulus for j in range(P)]
    differences=[(b-a)%modulus for a,b in zip(zero,actual)]
    assert all(value%P**15==0 for value in differences)
    slopes=[value//P**15 for value in differences]
    label='Middle sample ' if middle else 'Early sample '
    binary=middle_points.open('rb') if middle else None
    count=0
    for line in log.read_text().splitlines():
        if not line.startswith(label):
            continue
        index,a,b,text=line[len(label):].split()
        assert len(text)==65
        mask=int(text,16)
        assert mask&~allowed==0
        const=deriv=0
        while mask:
            bit=mask&-mask
            offset=bit.bit_length()-1
            const+=zero[offset]
            deriv+=slopes[offset]
            mask^=bit
        const%=modulus
        deriv%=P**(full-15)
        assert const%cutoff==0 and const//cutoff==int(a) and deriv==int(b)
        if binary is not None:
            binary.seek(16*(int(index)-1))
            assert unpack('<QQ',binary.read(16))==(int(a),int(b))
        count+=1
    if binary is not None:
        binary.close()
    assert count>100
    return count


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without Python optimization so that verification remains enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('early_log',type=Path)
    parser.add_argument('middle_log',type=Path)
    parser.add_argument('middle_points',type=Path)
    args=parser.parse_args()
    print(check(args.early_log),'early and',check(args.middle_log,args.middle_points),
          'middle samples match direct products')
