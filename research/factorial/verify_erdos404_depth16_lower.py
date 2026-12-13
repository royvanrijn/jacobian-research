#!/usr/bin/env python3
"""Check physical masks for the bridge to p^20 in the eight-layer window."""
import argparse
from array import array
from hashlib import sha256
from pathlib import Path
import sys

P = 257
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
ANCHOR_MASK = sum(1 << j for j in ANCHORS)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def weights(u):
    values = [1]
    for j in range(1, 8*P):
        values.append(values[-1] * (u * P**16 - 8*P+j) % P**20)
    return values


def decode(directory, values, layer, start, width, guard, count, filename):
    # Bits for a mask start at offset 'start' in its p-term interval.
    at = (8-layer)*P + start
    tables = []
    for j in range(0, width, 8):
        table = [0]
        for x in values[at+j:at+min(width, j+8)]:
            table.extend([v+x for v in table])
        tables.append(table)
    excluded = ANCHOR_MASK if layer != 1 else 0
    points = array('Q')
    with (directory/filename).open('rb') as masks:
        for encoded in masks:
            mask = int(encoded, 16)
            require(0 <= mask < 1 << width and not mask & excluded, 'sites')
            digits = mask.to_bytes(len(tables), 'little')
            value = sum(table[byte] for table, byte in zip(tables, digits, strict=True))
            high, low = divmod(value, P**guard)
            require(low == 0, 'incorrect lower digits')
            points.append(high % (P if layer == 5 else P**4))
            if len(points) == count:
                break
    require(len(points) == count, 'short catalogue')
    if layer == 5:
        require(len(set(points)) == P, 'missing digit')
    if sys.byteorder == 'big':
        points.byteswap()
    payload = points.tobytes()
    print(layer, count, sha256(payload).hexdigest(), flush=True)
    (directory/f'points{layer}').write_bytes(payload)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    folder = parser.parse_args().directory
    actual = weights(0)
    for i in range(7):
        covered = {0}
        for j in ANCHORS:
            value = actual[i*P+j]
            require(value % P**i == 0, 'anchor valuation')
            covered |= {(x+value//P**i) % P for x in covered}
        require(len(covered) == P, 'ordinary anchors')
    # Prefix of the terminal layer is checked separately by cyclic bitsets.
    for layer in (8, 7):
        decode(folder, actual, layer, 0, P, 11, 400000, f'bank{layer}')
    decode(folder, actual, 5, 0, P, 15, 93382, 'bank5')
    decode(folder, actual, 1, 37, 132, 16, 950000, 'terminal.txt')
    decode(folder, actual, 4, 0, P, 16, 140000, 'bank4')


if __name__ == '__main__':
    main()
