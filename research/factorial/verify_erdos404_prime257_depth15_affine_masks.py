#!/usr/bin/env python3
"""Check affine coefficients by literal factorial products, including the coarse carry."""
import argparse
from pathlib import Path
import re
import struct

p = 257
N = p**15
width = 3*p
guard = p**10
projection = p**3
order = p**4
modulus = p**17
ordinary = {4,9,43,115,143,165,199,211,234}


def weights(boundary):
    base=boundary-width
    values=[1]
    for j in range(1,2*p):
        values.append(values[-1]*(base+j)%modulus)
    return values


def coefficients(mask, offset, allowed, tables):
    used={j for j in range(mask.bit_length()) if (mask>>j)&1}
    assert used<=allowed
    sums=[sum(values[offset+j] for j in used)%modulus for values in tables]
    constant=sums[0]
    assert constant%guard==0
    delta=(sums[1]-constant)%modulus
    assert delta%N==0
    derivative=delta//N
    for u,v in zip((2,7),sums[2:]):
        assert v==(constant+N*u*derivative)%modulus
    return constant//guard,derivative


def expected(mask, offset, allowed, all_weights):
    q,b=coefficients(mask,offset,allowed,all_weights)
    low=q%projection
    high=q//projection
    if offset==0:
        high=(high+(low!=0))%order
    else:
        low=(-low)%projection
        assert b%p==0
        b//=p
    return low, high&0xffffffff, (b<<1)|(high>>32)



def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization so that verification remains enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("early_samples", type=Path)
    parser.add_argument("middle_log", type=Path)
    parser.add_argument("middle_stream", type=Path)
    parser.add_argument("early_records", type=Path)
    args = parser.parse_args()
    tables=[weights(u*N) for u in (0,1,2,7)]
    allowed=set(range(p))-ordinary

    early=[]
    for index, old_rank, digits in re.findall(
        r"^Early exact sample (\d+) (\d+) ([0-9a-f]{65})$",args.early_samples.read_text(),re.M
    ):
        mask=int(digits,16)
        record=expected(mask,0,allowed,tables)
        label,lo,hi=record
        high=lo|((hi&1)<<32)
        assert int(old_rank)==(label<<33)|((high+p**2*(hi>>1))%order)
        early.append(record)
    assert len(early)==170 and len(set(early))==170
    with args.early_records.open("wb") as out:
        for record in early:
            out.write(struct.pack("<III",*record))
    print(f"Computed {len(early)} expected early affine records by literal factorial products.")

    middle_allowed=set(sorted(allowed)[:240])
    count=0
    with args.middle_stream.open("rb") as stream:
        for index,_q,_derivative,digits in re.findall(
            r"^Middle sample (\d+) (\d+) (\d+) ([0-9a-f]{65})$",args.middle_log.read_text(),re.M
        ):
            stream.seek(12*(int(index)-1))
            actual=struct.unpack("<III",stream.read(12))
            check=expected(int(digits,16),p,middle_allowed,tables)
            assert check==actual,(index,check,actual)
            count+=1
    assert count==5452,count
    print(f"Verified {count} middle physical samples at u=0,1,2,7.")


if __name__ == "__main__":
    main()
