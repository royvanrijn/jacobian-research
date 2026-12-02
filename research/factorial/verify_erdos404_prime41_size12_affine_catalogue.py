#!/usr/bin/env python3
"""Verify exact zero-class joint catalogues modulo p^22, p^10 in W451 units."""

import argparse
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack

P = 41
WIDTH = 451
A_MOD = P**22
B_MOD = P**10
A_CLASS = P**18
B_CLASS = P**6
ANCHORS = {0, 2, 3, 4, 5, 10}


def free_sites():
    rows = Path("research/factorial/erdos404_reusable_palettes.txt").read_text().splitlines()
    footprint = 0
    for row in rows[P:P + P**2]:
        footprint |= int(row, 16)
    assert footprint.bit_count() == 57
    return [j for j in range(WIDTH-P) if j % P not in ANCHORS and
            (j < WIDTH-3*P or (footprint >> (j-(WIDTH-3*P))) & 1 == 0)]


def coefficient_tables(sites):
    a, b = 1, 0
    weights = [(a, b)]
    for i in range(1, WIDTH):
        x = i-WIDTH
        a, b = a*x % A_MOD, (a+b*x) % B_MOD
        weights.append((a, b))
    out = []
    for start in range(0, len(sites), 8):
        table = [(0, 0)]
        for site in sites[start:start+8]:
            a, b = weights[site]
            table += [(c+a, d+b) for c,d in table]
        out.append(table)
    return out


def verify(pair_path, mask_path, derivative_cut):
    sites = free_sites()
    assert len(sites) == 293
    tables = coefficient_tables(sites)
    width = len(tables)
    pairs = pair_path.read_bytes()
    masks = mask_path.read_bytes()
    assert len(pairs) % 8 == 0 and len(masks) * 8 == len(pairs) * width
    observed = set()
    old_m = 0
    guard = P**derivative_cut
    for (x,y) in iter_unpack('<II', pairs):
        mask = masks[old_m:old_m+width]
        old_m += width
        assert mask[-1] >> (len(sites)%8)==0
        a, b = 0, 0
        for table, entry in zip(tables, mask):
            c, d = table[entry]
            a += c
            b += d
        a %= A_MOD
        b %= B_MOD
        assert a % A_CLASS == 0 and b % guard == 0
        assert (x, y) == (a // A_CLASS, b // B_CLASS)
        observed.add((x,y))
    print(f'{len(pairs)//8} masks, {len(observed)} distinct affine pairs, '
          f'{len({a for a,_ in observed})} distinct constants, guard p^{derivative_cut}')
    print(f'{sha256(pairs).hexdigest()} pairs')
    print(f'{sha256(masks).hexdigest()} masks')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument("pairs", type=Path)
    parser.add_argument("masks", type=Path)
    parser.add_argument("derivative_cut", type=int, choices=range(6,10))
    args = parser.parse_args()
    verify(args.pairs, args.masks, args.derivative_cut)
