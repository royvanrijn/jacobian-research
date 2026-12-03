#!/usr/bin/env python3
"""Replay every depth-sixteen auxiliary physical mask and its rescaled shift."""
import argparse
from pathlib import Path
import struct

P = 257
N = P**16
W = 6*P
MOD = P**21
GUARD = P**13
PROJECTION = P**4
GROUP = PROJECTION**2
ANCHORS = {4,9,43,115,143,165,199,211,234}


def weights(start, count, modulus):
    values=[1]
    for j in range(1,count):
        values.append(values[-1]*(start+j)%modulus)
    return values


def encode(value):
    high,low=divmod(value,PROJECTION)
    return struct.pack("<III",low&0xffffffff,high&0xffffffff,(low>>32)|((high>>32)<<1))


def main(source, output):
    actual=weights(N-W,3*P+1,MOD)
    factor=actual[3*P]
    assert factor%P**3==0 and factor%P**4!=0
    inverse=pow(factor//P**3,-1,GROUP)
    masks=set()
    shifts=set()
    count=0
    for line in source.read_text().splitlines():
        high,low,text=line.split()
        assert len(text)==65
        mask=int(text,16)
        assert mask not in masks and mask.bit_length()<=P
        masks.add(mask)
        used={j for j in range(P) if (mask>>j)&1}
        assert not used&ANCHORS
        value=sum(actual[j] for j in used)%MOD
        assert value%GUARD==0
        value//=GUARD
        assert value==int(low)+(int(high)<<64)
        shifts.add(value*inverse%GROUP)
        count+=1
    assert count==369 and len(shifts)==369
    by_low=len({value%PROJECTION for value in shifts})
    output.write_bytes(
        b"".join(encode(value) for value in sorted(shifts,key=lambda x:(x%PROJECTION,x//PROJECTION)))
    )
    print(f"Checked {count} distinct physical masks and {len(shifts)} exact shifts over {by_low} low labels.")
    print("Embedding inverse modulo p^8",inverse)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--masks",type=Path,default=Path(__file__).with_name(
        "erdos404_prime257_depth16_auxiliary_masks.txt"
    ))
    args=parser.parse_args()
    main(args.masks,args.output)
