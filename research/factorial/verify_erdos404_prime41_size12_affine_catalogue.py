#!/usr/bin/env python3
"""Verify binary witnesses for depth-twelve affine catalogue points."""

import argparse
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack

P = 41
ANCHORS = {0, 2, 3, 4, 5, 10}


def free_sites(width):
    rows = Path("research/factorial/erdos404_reusable_palettes.txt").read_text().splitlines()
    footprint = 0
    for row in rows[P:P + P**2]:
        footprint |= int(row, 16)
    assert footprint.bit_count() == 57
    return [j for j in range(width-P) if j % P not in ANCHORS and
            (j < width-3*P or (footprint >> (j-(width-3*P))) & 1 == 0)]


def coefficient_tables(sites, width, a_mod, b_mod, boundary):
    a, b = 1, 0
    weights = [(a, b)]
    for i in range(1, width):
        x = boundary-width+i
        a, b = a*x % a_mod, (a+b*x) % b_mod
        weights.append((a, b))
    out = []
    for start in range(0, len(sites), 8):
        table = [(0, 0)]
        for site in sites[start:start+8]:
            a, b = weights[site]
            table += [(c+a, d+b) for c,d in table]
        out.append(table)
    return out


def verify(pair_path, mask_path, derivative_cut, width=451, constant_class=0, derivative_class=0,
           parameter_digits=0, origin=0):
    depth = width//P-1
    a_mod, b_mod = P**(depth+12), P**depth
    if not (0 <= parameter_digits < depth and 0 <= origin < P**parameter_digits):
        raise ValueError("invalid boundary progression")
    if not max(0, depth-4-parameter_digits) <= derivative_cut < depth:
        raise ValueError("derivative guard outside the supported range for this width")
    a_cut, b_cut = P**(depth+8), P**derivative_cut
    derivative_divisor = P**max(0, depth-4-parameter_digits)
    derivative_scale = P**max(0, 4+parameter_digits-depth)
    if not (0 <= constant_class < a_cut and 0 <= derivative_class < b_cut):
        raise ValueError("lower classes must be canonical residues")
    sites = free_sites(width)
    if len(sites) != 35*depth-57:
        raise ValueError("wrong number of primary sites")
    tables = coefficient_tables(sites, width, a_mod, b_mod, P**12*origin)
    record_size = len(tables)
    pairs = pair_path.read_bytes()
    masks = mask_path.read_bytes()
    if len(pairs) % 8 or len(masks) * 8 != len(pairs) * record_size:
        raise ValueError("inconsistent point and mask stream lengths")
    observed = set()
    old_m = 0
    for (x,y) in iter_unpack('<II', pairs):
        mask = masks[old_m:old_m+record_size]
        old_m += record_size
        if int.from_bytes(mask, 'little') >> len(sites):
            raise ValueError("mask contains a bit outside the primary sites")
        a, b = 0, 0
        for table, entry in zip(tables, mask):
            c, d = table[entry]
            a += c
            b += d
        a = (a-constant_class) % a_mod
        b = (b-derivative_class) % b_mod
        point = a//a_cut, (b//derivative_divisor*derivative_scale) % P**4
        if a % a_cut or b % b_cut or (x,y) != point:
            raise ValueError(f"point {old_m//record_size} does not match its witness")
        observed.add((x,y))
    print(f'{len(pairs)//8} masks, {len(observed)} distinct affine pairs, '
          f'{len({a for a,_ in observed})} distinct constants, guard p^{derivative_cut}')
    print(f'{sha256(pairs).hexdigest()} pairs')
    print(f'{sha256(masks).hexdigest()} masks')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument("pairs", type=Path)
    parser.add_argument("masks", type=Path)
    parser.add_argument("derivative_cut", type=int)
    parser.add_argument("--width", type=int, default=451, choices=range(6*P, 12*P, P))
    parser.add_argument("--constant-class", type=int, default=0)
    parser.add_argument("--derivative-class", type=int, default=0)
    parser.add_argument("--parameter-origin", type=int, default=0)
    parser.add_argument("--parameter-digits", type=int, default=0)
    args = parser.parse_args()
    verify(args.pairs, args.masks, args.derivative_cut, args.width,
           args.constant_class, args.derivative_class, args.parameter_digits,
           args.parameter_origin)
