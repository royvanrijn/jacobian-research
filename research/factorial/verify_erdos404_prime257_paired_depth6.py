#!/usr/bin/env python3
"""Verify the two extra disjoint p=257 paired-anchor catalogues."""

import argparse
from hashlib import sha256
from math import factorial
from pathlib import Path

P = 257
UPPER = P**2
GUARD = P**4
FULL = P**6


def verify(path: Path) -> None:
    raw = path.read_bytes()
    masks = [int(line, 16) for line in raw.splitlines()]
    if len(masks) != 2 * UPPER:
        raise ValueError(f"expected {2 * UPPER} paired-anchor masks, got {len(masks)}")
    whole = factorial(P - 1)
    weights = [((-1)**j * (whole // factorial(P - 1 - j))) % FULL for j in range(P)]
    allocations = ((0, 37, 37, 90), (128, 165, 165, 218))
    used = set()
    for group, (base_start, base_stop, start, stop) in enumerate(allocations):
        base_sites = set(range(base_start, base_stop))
        upper_sites = set(range(start, stop))
        sites = base_sites | upper_sites
        if base_sites & upper_sites or sites & used or len(upper_sites) != 53:
            raise ValueError(f"invalid physical allocation for group {group}")
        used |= sites
        group_weights = weights[start:stop]
        for high, bits in enumerate(masks[group * UPPER:(group + 1) * UPPER]):
            if not 0 <= bits < 1 << len(group_weights):
                raise ValueError(f"group {group}, upper residue {high}: mask outside physical sites")
            value = sum(weight for offset, weight in enumerate(group_weights)
                        if bits >> offset & 1) % FULL
            if value != high * GUARD:
                raise ValueError(f"group {group}, upper residue {high}: incorrect sum {value}")
        print(f"Group {group}: all {UPPER} upper residues on offsets {start}–{stop - 1}.")
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path)
    verify(parser.parse_args().masks)
