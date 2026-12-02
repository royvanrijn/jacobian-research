#!/usr/bin/env python3
"""Verify independent high-digit menus for the existing depth-six cover."""

import lzma
from math import factorial
from pathlib import Path

PRIME = 257
FIRST = 149
LOWER = PRIME**6


def verify(depth: int, last: int) -> None:
    modulus = PRIME**depth
    expected = PRIME**(depth - 6)
    span = last - FIRST + 1
    product = factorial(PRIME - 1)
    weights = [
        ((-1)**j * (product // factorial(PRIME - j - 1))) % modulus
        for j in range(FIRST, last + 1)
    ]

    path = Path(__file__).with_name(f"erdos404_prime257_depth{depth}_masks.txt.xz")
    count = 0
    with lzma.open(path, "rt", encoding="ascii") as records:
        for digits, line in enumerate(records):
            mask = int(line, 16)
            if mask < 0 or mask >> span:
                raise ValueError(f"Depth {depth} mask {digits} uses a site outside the menu")
            value = 0
            while mask:
                bit = mask & -mask
                value += weights[bit.bit_length() - 1]
                mask ^= bit
            if value % modulus != digits * LOWER:
                raise ValueError(f"Depth {depth} mask {digits} gives the wrong residue")
            count += 1
    if count != expected:
        raise ValueError(f"Depth {depth} requires {expected} masks, got {count}")
    print(f"{PRIME}^{depth}: offsets {FIRST} through {last} realize "
          f"all {count} classes above the six-digit cutoff")


if __name__ == "__main__":
    verify(7, 224)
    verify(8, 236)
