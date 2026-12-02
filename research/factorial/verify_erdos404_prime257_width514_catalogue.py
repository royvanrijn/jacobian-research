#!/usr/bin/env python3
"""Replay the affine early menus before the verified depth-eight suffix."""

import lzma
from math import factorial, prod
from pathlib import Path
import sys

PRIME = 257
WIDTH = 2*PRIME
ANCHORS = frozenset((4, 9, 43, 115, 143, 165, 199, 211, 234))
SITES = tuple(j for j in range(PRIME) if j not in ANCHORS)[:16*14]


def verify(depth: int) -> None:
    modulus = PRIME**(depth+1)
    sample = PRIME**depth
    expected = PRIME**(depth-8)
    low = PRIME**9
    normalization = factorial(WIDTH - 1)
    constant = [((-1)**j * (normalization // factorial(WIDTH-j-1))) % modulus
                for j in range(PRIME)]
    evaluated = [prod(range(sample-WIDTH+1, sample-WIDTH+j+1)) % modulus
                 for j in range(PRIME)]

    anchors = {0}
    for j in ANCHORS:
        anchors |= {(x+constant[j]) % PRIME for x in anchors}
    if len(anchors) != PRIME:
        raise ValueError("Ordinary anchors leave a residue missing")
    suffix_multiplier = normalization // factorial(PRIME-1)
    if suffix_multiplier % PRIME or suffix_multiplier % PRIME**2 == 0:
        raise ValueError("Incorrect suffix valuation")

    allowed = sum(1 << j for j in SITES)
    path = Path(__file__).with_name(f"erdos404_prime257_width514_depth{depth}_masks.txt.xz")
    count = 0
    with lzma.open(path, "rt", encoding="ascii") as records:
        for high, line in enumerate(records):
            mask = int(line, 16)
            if mask < 0 or mask & ~allowed:
                raise ValueError(f"Depth {depth} mask {high} uses a reserved site")
            value = moved = 0
            while mask:
                bit = mask & -mask
                j = bit.bit_length()-1
                value += constant[j]
                moved += evaluated[j]
                mask ^= bit
            if value % modulus != high * low or moved % modulus != high * low:
                raise ValueError(f"Depth {depth} mask {high} fails the constant or derivative guard")
            count += 1
    if count != expected:
        raise ValueError(f"Depth {depth} expected {expected} masks, got {count}")
    print(f"{PRIME}^{depth}: all {count} early shifts above {PRIME}^9 occur at both evaluation points")


if __name__ == "__main__":
    for target in map(int, sys.argv[1:] or ("9", "10")):
        if target not in (9, 10):
            raise ValueError("Expected depth 9 or 10")
        verify(target)
