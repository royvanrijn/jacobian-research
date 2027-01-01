"""Verify the comparison packing and bound arbitrary repairs after puncturing."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from check_fingerprints import DATA, SEEDS, read_csv, require, write_csv


def shorter():
    # Jordan Boisclair, via https://aeb.win.tue.nl/codes/cwc/d8/a52.8.5.124H
    data = (DATA / "a52.8.5.124H").read_bytes()
    require(sha256(data).hexdigest() ==
            "2fccaafc620c5bbfc36ad95282ae2f704c26755306a703d35c4966ac1a84c5bc",
            "different 52-point input")
    header, *lines = data.splitlines()
    require(header == b"$BASE=16" and len(lines) == 124, "wrong code size")
    words = [int(line, 16) for line in lines]
    require(all(0 <= x < 2**52 and x.bit_count() == 5 for x in words), "binary weight")
    require(max((a & b).bit_count() for a, b in combinations(words, 2)) == 1, "overlap")
    pairs = [(0, 1), (2, 3), (4, 10), (5, 11), (6, 16), (7, 17), (8, 14),
             (9, 15), (12, 18), (13, 19)] + [(i, i+16) for i in range(20, 36)]
    require(sorted(v for p in pairs for v in p) == list(range(52)), "point pairing")
    rows = [tuple(((x >> a) & 1) + 2*((x >> b) & 1) for a, b in pairs) for x in words]
    require(all(3 not in r and r.count(0) == 21 for r in rows), "ternary weight")
    require(max(sum(x == y != 0 for x, y in zip(a, b))
                for a, b in combinations(rows, 2)) == 1, "ternary overlap")
    print("Boisclair conversion: 124 ternary rows of length 26, maximum one shared mark")
    return rows


def comparison():
    # Robert Łojewski, via https://aeb.win.tue.nl/codes/cwc/d8/a54.8.5.140H
    data = (DATA / "a54.8.5.140H").read_bytes()
    require(sha256(data).hexdigest() ==
            "d4a2e1fcde2b66379d5fdfd6fb8622d3cbd35240b6b67398b7c157d6ffdd7b99",
            "different input")
    header, *lines = data.splitlines()
    require(header == b"$BASE=16" and len(lines) == 140, "wrong code size")
    words = [int(line, 16) for line in lines]
    require(all(0 <= x < 2**54 and x.bit_count() == 5 for x in words), "binary weight")
    require(max((a & b).bit_count() for a, b in combinations(words, 2)) == 1, "overlap")
    pairs = []
    for i, j in combinations(range(54), 2):
        if all(not (x >> i & x >> j & 1) for x in words):
            if i:
                pairs.append((i, j))
            else:
                require(j >= 45, "unexpected unused pair")
    require(len(pairs) == 22, "wrong number of pairs away from 0")
    pairs.extend([(0, 45), (46, 47), (48, 49), (50, 51), (52, 53)])
    require(sorted(v for p in pairs for v in p) == list(range(54)), "point pairing")
    rows = []
    dropped = []
    for i, x in enumerate(words):
        row = tuple(((x >> a) & 1) + 2*((x >> b) & 1) for a, b in pairs)
        if 3 in row:
            dropped.append(i)
        else:
            rows.append(row)
    require(dropped == [60, 62, 65, 67], "different deletion")
    require(len(set(rows)) == 136 and all(r.count(0) == 22 for r in rows), "weight")
    require(max(sum(x == y != 0 for x, y in zip(a, b))
                for a, b in combinations(rows, 2)) == 1, "ternary overlap")
    print("Łojewski conversion: 136 ternary rows of length 27, maximum one shared mark")
    return rows


def core(rows, j):
    return [frozenset((i, x) for i, x in enumerate(r[:j]+r[j+1:]) if x)
            for r in rows if r[j] == 0]


def candidates(fixed):
    """Enumerate sets of >=5 marks that share at most one with each fixed row."""
    counts = Counter(p for r in fixed for p in r)
    require(len(counts) == 52 and min(counts.values()) >= 9, "too few suppliers")
    require(all(len(r) == 5 for r in fixed) and
            max(len(a & b) for a, b in combinations(fixed, 2)) == 1, "bad core")
    edges = {p: {q for q in counts if q > p and q[0] != p[0]
                 and not any(p in r and q in r for r in fixed)} for p in counts}

    def visit(chosen, left):
        if len(chosen)+len(left) < 5:
            return
        if len(chosen) >= 5:
            yield frozenset(chosen)
        for p in sorted(left):
            yield from visit(chosen+[p], left & edges[p])

    return list(visit([], set(counts)))


def punctures():
    rows = read_csv(DATA / "fingerprints27.csv", 27)
    full = []
    for seed in SEEDS:
        for j in range(27):
            x = [0]*27
            for t, positions in enumerate(seed, 1):
                for i in positions:
                    x[(i+j) % 27] = t
            full.append(tuple(x))
    require(len(set(full)) == 135 and set(rows) <= set(full), "unexpected codebook")
    histogram = Counter()
    best = 0
    for j in range(27):
        large = core(full, j)
        require(len(large) == 110 and not candidates(large), "extendible full core")
        fixed = core(rows, j)
        new = candidates(fixed)
        require(all(len(r) == 5 for r in new), "larger candidate")
        histogram[len(fixed), len(new)] += 1
        # Once the candidates all have weight five, the same supplier
        # argument forbids sharing two marks between two new rows.
        for n in range(len(new), -1, -1):
            if any(all(len(a & b) <= 1 for a, b in combinations(s, 2))
                   for s in combinations(new, n)):
                best = max(best, len(fixed)+n)
                break
    require(histogram == {(104, 6): 15, (104, 7): 3, (104, 8): 1,
                          (105, 5): 5, (105, 6): 3}, "different counts")
    require(best == 110, "different maximum")
    print("27 punctures of the 135-row code: 110 fixed rows, no additions")
    print("27 punctures of the 128-row code: largest completion", best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="new file for the 136-row conversion")
    parser.add_argument("--short", type=Path, help="new file for the 124-row conversion")
    options = parser.parse_args()
    short = shorter()
    table = comparison()
    punctures()
    if options.short:
        write_csv(options.short, short)
    if options.export:
        write_csv(options.export, table)
