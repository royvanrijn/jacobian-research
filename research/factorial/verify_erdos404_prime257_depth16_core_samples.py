#!/usr/bin/env python3
"""Check physical core samples against the actual depth-sixteen streams."""
import argparse
from pathlib import Path
import re
import struct

p = 257
core_width = 3*p
guard = p**10
projection = p**4
modulus = p**18
ordinary = {4,9,43,115,143,165,199,211,234}


def weights(start, count, modulus):
    values=[1]
    for j in range(1,count):
        values.append(values[-1]*(start+j)%modulus)
    return values


def encode(value):
    high,low=divmod(value,projection)
    return low&0xffffffff,high&0xffffffff,(low>>32)|((high>>32)<<1)


def analyse(mask, values, offset, allowed):
    used={j for j in range(mask.bit_length()) if (mask>>j)&1}
    assert used<=allowed
    value=sum(values[offset+j] for j in used)%modulus
    assert value%guard==0
    return encode(value//guard)


def main(middle_log, middle_stream, expected_early, parameter):
    N=p**16*parameter
    actual=weights(N-core_width,2*p,modulus)
    local=weights(N-2*p,p,p**17)
    allowed=set(range(p))-ordinary
    early_source=Path(__file__).with_name("erdos404_prime257_depth15_first_early_samples.txt")

    early=[]
    for _index,_old_rank,digits in re.findall(
        r"^Early exact sample (\d+) (\d+) ([0-9a-f]{65})$",early_source.read_text(),re.M
    ):
        early.append(analyse(int(digits,16),actual,0,allowed))
    assert len(early)==170 and len(set(early))==170
    with expected_early.open("wb") as out:
        for record in early:
            out.write(struct.pack("<III",*record))
    print(f"Computed {len(early)} expected early records by literal factorial products.")

    middle_allowed=set(sorted(allowed)[:240])
    count=0
    with middle_stream.open("rb") as stream:
        for index,qhigh,qlow,digits in re.findall(
            r"^Middle sample (\d+) (\d+) (\d+) ([0-9a-f]{65})$",middle_log.read_text(),re.M
        ):
            mask=int(digits,16)
            used={j for j in range(mask.bit_length()) if (mask>>j)&1}
            assert used<=middle_allowed
            sum_local=sum(local[j] for j in used)%p**17
            assert sum_local%p**9==0
            assert sum_local//p**9==int(qhigh)*(1<<64)+int(qlow)
            stream.seek(12*(int(index)-1))
            packed=stream.read(12)
            if len(packed)<12:
                raise RuntimeError("middle stream shorter than sample log")
            actual_packed=struct.unpack("<III",packed)
            check=analyse(mask,actual,p,middle_allowed)
            assert check==actual_packed,(index,check,actual_packed)
            count+=1
    assert count==5452,count
    print(f"Verified {count} middle physical samples at the literal {parameter}*p^16 boundary.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("middle_log",type=Path)
    parser.add_argument("middle_stream",type=Path)
    parser.add_argument("expected_early",type=Path)
    parser.add_argument("--parameter",type=int,default=1)
    args=parser.parse_args()
    if not 0<=args.parameter<p**2:
        parser.error("parameter must be in [0, p^2)")
    main(args.middle_log,args.middle_stream,args.expected_early,args.parameter)
