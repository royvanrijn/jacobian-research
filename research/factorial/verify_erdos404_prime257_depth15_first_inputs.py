#!/usr/bin/env python3
"""Replay sampled depth-fifteen mask arithmetic and the completed core bitmap."""

import argparse
from pathlib import Path
import struct

from verify_erdos404_prime257_depth13_inputs import ANCHOR_MASK


P = 257
PROJECTION = P**3
ORDER = P**4
MODULUS = P**17
CUTOFF = P**10


def actual_weights():
    """Compute factorial products in the three-layer normalization at P**15."""
    base = P**15 - 3 * P
    weights = [1]
    for offset in range(1, 2 * P):
        weights.append(weights[-1] * (base + offset) % MODULUS)
    return weights


def check_samples(log_path, stream_path, weights, middle):
    label = "Middle sample " if middle else "Early exact sample "
    offset = P if middle else 0
    sites = [site for site in range(P) if not ((ANCHOR_MASK >> site) & 1)]
    if middle:
        sites = sites[:240]
    allowed = sum(1 << site for site in sites)
    seen = set()
    with log_path.open() as log, stream_path.open("rb") as stream:
        for line in log:
            if not line.startswith(label):
                continue
            index_text, *_, mask_text = line[len(label):].split()
            index = int(index_text)
            mask = int(mask_text, 16)
            assert index > 0 and index not in seen
            assert len(mask_text) == 65 and mask & ~allowed == 0
            seen.add(index)
            count = sum(weights[offset + site] for site in sites if (mask >> site) & 1)
            value = (count % MODULUS) // CUTOFF
            assert count % CUTOFF == 0
            low = value % PROJECTION
            if middle:
                packed = ((-low % PROJECTION) << 33) | (value // PROJECTION)
            else:
                packed = (low << 33) | ((value // PROJECTION + (low != 0)) % ORDER)

            stream.seek(8 * (index - 1))
            (actual,) = struct.unpack("<Q", stream.read(8))
            assert packed == actual, (index, packed, actual)
    assert seen, f"No physical mask samples in {log_path}"
    return len(seen)


def check_full_bitmap(path):
    assert path.stat().st_size == 8 * ((ORDER + 63) // 64)
    whole_bytes = ORDER // 8
    block = 1 << 22
    with path.open("rb") as bitmap:
        while whole_bytes:
            count = min(whole_bytes, block)
            assert bitmap.read(count) == b"\xff" * count
            whole_bytes -= count
        padding = bitmap.read()
        assert padding[0] == (1 << (ORDER % 8)) - 1
        assert padding[1:] == b"\0" * (len(padding) - 1)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization so that verification remains enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("early_samples", type=Path)
    parser.add_argument("early_stream", type=Path)
    parser.add_argument("middle_log", type=Path)
    parser.add_argument("middle_stream", type=Path)
    parser.add_argument("core_bitmap", type=Path)
    args = parser.parse_args()
    weights = actual_weights()
    early = check_samples(args.early_samples, args.early_stream, weights, middle=False)
    middle = check_samples(args.middle_log, args.middle_stream, weights, middle=True)
    check_full_bitmap(args.core_bitmap)
    print(f"{early} early and {middle} middle physical samples match the packed streams.")
    print(f"Host byte replay confirms all {ORDER:,} core residues.")


if __name__ == "__main__":
    main()
