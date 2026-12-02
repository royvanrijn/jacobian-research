#!/usr/bin/env python3
"""Verify projected correction menus in a terminal 123-site window."""

from math import factorial
from pathlib import Path
import re

from verify_erdos404_prime41_size8 import ANCHOR_OFFSETS, PRIME


WITNESSES = Path(__file__).with_name("erdos404_reusable_terminal_masks.txt")
LAYER_SITES = tuple(j for j in range(PRIME) if j not in ANCHOR_OFFSETS)[:25]
SITES = LAYER_SITES + tuple(PRIME + j for j in LAYER_SITES)
WIDTH = 3 * PRIME
LOW_EXPONENT = 8


def verify_terminal_masks(path: Path = WITNESSES) -> tuple[int, int, int]:
    # N=0 specialization of (N-WIDTH+j)!/(N-WIDTH)! as a polynomial.
    weights = [(-1) ** j * (factorial(WIDTH - 1) // factorial(WIDTH - 1 - j)) for j in SITES]
    low = PRIME**LOW_EXPONENT
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) != 142 or lines[0] != "0" * 13:
        raise ValueError("the witness file must contain 142 masks including the empty mask")
    corrections = []
    previous = -1
    for line in lines:
        if not re.fullmatch(r"[0-9a-f]{13}", line):
            raise ValueError("a witness is not a fixed-width hexadecimal mask")
        mask = int(line, 16)
        if mask <= previous or mask >> len(SITES):
            raise ValueError("a witness is out of order or uses a site outside the correction pool")
        value = sum(weight for bit, weight in enumerate(weights) if mask >> bit & 1)
        if value % low:
            raise ValueError("a witness does not preserve the eight local low digits")
        corrections.append(value // low)
        previous = mask

    counts = tuple(len({value % PRIME**h for value in corrections}) for h in (1, 2, 3))
    if counts != (40, 135, 142):
        raise ValueError("a projected support cardinality is incorrect")
    return counts


if __name__ == "__main__":
    counts = verify_terminal_masks()
    print(f"Verified 142 masks with projected support sizes {counts} modulo 41, 41^2 and 41^3.")
