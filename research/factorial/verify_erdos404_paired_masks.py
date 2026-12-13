"""Decode the joint catalogue, evaluate factorial products, and prepare exact tests."""

from collections import Counter
import lzma
from pathlib import Path
import struct
import sys

from verify_erdos404_joint_payment import (
    ANCHORS, INPUT, P, POOLS, TARGET, evaluator, require, values,
)


def decode(directory):
    extra = INPUT.with_name("erdos404_paired_extension.bin.xz")
    raw = lzma.decompress(INPUT.read_bytes()) + lzma.decompress(extra.read_bytes())
    require(len(raw) == 322382*15, "catalogue size")
    codes = [int.from_bytes(raw[i:i+15], "little") for i in range(0, len(raw), 15)]
    masks = [0]*len(codes)
    for layer, width, count in POOLS:
        with (directory/f"masks{layer}").open("rb") as stream:
            pool = sorted(int(line, 16) for line in stream)
        require(len(pool) == count, "pool length")
        radix = 1 << (count-1).bit_length()
        excluded = sum(1 << (j*P+i) for j in range(width) for i in ANCHORS)
        for k, code in enumerate(codes):
            codes[k], i = divmod(code, radix)
            mask = pool[i]
            require(0 <= mask < 1 << (width*P) and not mask & excluded, "pool mask")
            masks[k] |= mask << ((10-layer)*P)
        del pool
    require(not any(codes) and len(set(masks)) == len(masks), "padding or duplicate")
    return masks


def points(directory):
    evaluate = evaluator(values())
    sizes = Counter()
    both = 0
    with (directory/"paired.bin").open("wb") as stream:
        for mask in decode(directory):
            a, b = evaluate(mask)
            z = a // P**21 % P
            require(a % P**28 == TARGET+z*P**21 and b % P**2 == 0,
                    "payment or derivative")
            sizes[z] += 1
            if z == 237 and mask >> 1213 & mask >> 1181 & 1:
                both += 1
            stream.write(struct.pack("<HHH257s", z, a // P**28, b // P**2,
                                     mask.to_bytes(257, "little")))
    require(len(sizes) == P and (min(sizes.values()), max(sizes.values())) == (1146, 1349),
            "row sizes")
    require(sizes[237] == 1146 and both == 219, "three-site obstruction")
    print("masks", sizes.total(), "smallest row", sizes[237], "double removal", both)


def external(directory):
    # The additional two layers precede the original twelve. Their
    # nonanchors are evaluated in (N-14p)! units at the actual class.
    x = 2*P**18
    w = [1]
    for i in range(1, 2*P+1):
        w.append(w[-1]*(x-14*P+i) % P**19)
    require(w[-1] % P**2 == 0 and w[-1] % P**3 != 0, "change of units")
    inverse = pow(w[-1] // P**2, -1, P**4)
    forbidden = sum(1 << (j*P+i) for j in range(2) for i in ANCHORS)
    shifts = []
    for line in INPUT.with_name("erdos404_paired_shifts14.txt").read_text().splitlines():
        mask = int(line, 16)
        require(0 <= mask < 1 << (2*P) and not mask & forbidden, "external sites")
        a = sum(w[i] for i in range(2*P) if mask >> i & 1)
        require(a % P**15 == 0, "external guard")
        shifts.append(a // P**15 * inverse % P**4)
    require(len(shifts) == len(set(shifts)) == 128, "external shifts")
    (directory/"paired14.txt").write_text("".join(f"{s}\n" for s in shifts))
    print("external shifts", len(shifts))


def ordinary():
    values = [1]
    for i in range(1, P):
        values.append(i*values[-1] % P)
    choices = [(i, s*values[i] % P) for i in range(P) if i not in ANCHORS for s in (-1, 1)]
    single = {a for _, a in choices}
    double = {(a+b) % P for i, a in choices for j, b in choices if i != j}
    require(len(single) == 212 and len(double) == P, "single-layer edits")
    for i in (4, 9):
        single |= {(a+values[i]) % P for a in single}
    require(len(single) == P, "two anchors")


if __name__ == "__main__":
    d = Path(sys.argv[1])
    ordinary()
    external(d)
    points(d)
