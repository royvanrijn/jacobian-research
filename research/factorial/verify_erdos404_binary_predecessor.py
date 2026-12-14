"""Primitive phase widths and the binary predecessor obstruction at p=257.

CPython 3.12 and NumPy. All numerical comparisons are integer comparisons.
Input direction v uses local factorial units. The phase calculation uses
the actual embedding multiplier, even between different valuation layers.
"""

from itertools import product
from math import prod
from pathlib import Path

import numpy as np


P = 257
LOW = P**19
C = 1 << 14
D = 4**59
SCALE = 10**6
HERE = Path(__file__).parent
LAYERS = (9, 10, *range(13, 21))
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}
EXTRA = {45, 59, 71, 73, 122, 130, 160, 171, 181, 201}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def records(name):
    lines = iter((HERE / name).read_text(encoding="ascii").splitlines())
    if name.endswith("_tagged.txt"):
        for _ in range(6):   # the twelve-layer control uses a different normalization
            header = list(map(int, next(lines).split()))
            require(header[0] == 12, "control header")
            for _ in range(header[-1]):
                next(lines)
    return lines


def weights():
    # Entire 20-layer polynomial, no division by the embedding product.
    a, b = [1], [0]
    for t in range(1, 20 * P):
        w = t - 20 * P
        b.append((a[-1] + w * b[-1]) % LOW)
        a.append(w * a[-1] % P**38)
    return a, b


def width(rows, digits, r):
    # For every character choose 32 (possibly repeated) inequalities.
    # Price penalizes overused columns. Only the resulting ratio matters.
    require(1 <= len(rows) <= 128 and 1 <= r <= 32, "price bounds")
    coeff = np.abs(np.asarray(rows, dtype=np.int64))
    require(coeff.shape[1] <= P and coeff.max() <= r and coeff.max(axis=1).min() > 0,
            "word bounds")
    a = np.arange(1, 129, dtype=np.int64)
    dist = np.outer(a, np.asarray(digits, dtype=np.int64)) % P
    dist = np.minimum(dist, P-dist)
    require(dist.min() > 0, "zero frequency")
    load = np.zeros((128, coeff.shape[1]), dtype=np.int64)
    total = np.zeros(128, dtype=np.int64)
    best = total.copy()
    for _ in range(32):
        gap = load.max(axis=1, keepdims=True) - load
        prices = np.right_shift(1 << 24, np.minimum(24, 2 * gap // r))
        choice = ((prices @ coeff.T) // dist).argmin(axis=1)
        total += dist[a-1, choice]
        load += coeff[choice]
        best = np.maximum(best, SCALE * total // (P * load.max(axis=1)))
    return best


def tags(lines, j, i, r, low):
    jj, layer, index, radius, count = map(int, next(lines).split())
    require((jj, layer, index, radius) == (20, j, i, r) and 1 <= count <= 128,
            "seed header")
    powers = (1, 9, 81) if r < 16 else (1, 17)
    seeds, digits = [], []
    for _ in range(count):
        v = tuple(x-r for x in bytes.fromhex(next(lines)))
        require(len(v) == len(low) and max(map(abs, v)) <= r, "seed bound")
        require(sum(x*t for x, t in zip(low, v, strict=True)) == 0, "seed integer sum")
        require(all(v[2*k] == 2*v[2*k+1] for k in range(len(powers))), "seed pair")
        digit = sum(u*v[2*k+1] for k, u in enumerate(powers)) % P
        if digit:
            seeds.append(v)
            digits.append(digit)
    # The stored seeds also provide all 257 digits in the repeated sumset.
    words = {0: (0,)*len(low)}
    for _ in range(10):
        old = list(words.items())
        for (v, x), (y, w) in product(zip(seeds, digits, strict=True), old):
            z = (x+y) % P
            if z in words:
                continue
            t = tuple(l+h for l, h in zip(v, w, strict=True))
            if max(map(abs, t)) <= r:
                words[z] = t
                words[-z % P] = tuple(-h for h in t)
        if len(words) == P:
            return seeds, digits, len(powers)
    raise ValueError("incomplete repeated fibre")


def main():
    a, b = weights()
    sums = {0}
    for t in sorted(ANCHORS):
        sums |= {(s+a[t]) % P for s in sums}
    require(len(sums) == P and not (ANCHORS & EXTRA), "anchor coverage")
    actual = records("erdos404_depth19_virtual.txt")
    model = records("erdos404_depth19_tagged.txt")
    used = set()
    true, artificial = [], []
    pairs = 0
    for j in LAYERS:
        units = prod(range(j, 20)) % P
        sites = sorted(set(range(P)) - ANCHORS - (EXTRA if j >= 13 else set()))
        n = 3 if j <= 10 else 2
        for i in range(n):
            pos = [(20-j)*P+t for t in sites[i::n]]
            require(not used.intersection(pos), "site collision")
            used.update(pos)
            layer, index, r, count = map(int, next(actual).split())
            require((j, i) == (layer, index) and 1 <= count <= 128, "group header")
            rows, digits = [], []
            for _ in range(count):
                d, data = next(actual).split()
                v = tuple(x-r for x in bytes.fromhex(data))
                require(len(v) == len(pos) and max(map(abs, v)) <= r, "actual word")
                c = sum(x*a[t] for x, t in zip(v, pos, strict=True))
                e = sum(x*b[t] for x, t in zip(v, pos, strict=True))
                digit = int(d)*units % P
                require(c % P**38 == P**37 * digit and e % LOW == 0, "Taylor guard")
                rows.append(v)
                digits.append(digit)
            true.append(width(rows, digits, r))
            vs, ds, size = tags(model, j, i, r, [a[t] % LOW for t in pos])
            artificial.append(width(vs, [x*units % P for x in ds], r))
            pairs += size
    require(len(used) == 2400 and pairs == 59 and len(true) == 22, "allocation")
    require(next(actual, None) is None and next(model, None) is None, "trailing input")
    require(P**18 > 4096*C*D, "separation")
    for groups, name in [(true, "factorial"), (artificial, "binary model")]:
        minima = [int(sum(groups[l:h]).min()) for l, h in ((0,6), (6,13), (13,22))]
        joint = int(sum(groups).min())
        require(min(minima) > SCALE//2 and 5*joint > 9*SCALE, "insufficient width")
        print(name, "minima in millionths", minima, "joint", joint)


if __name__ == "__main__":
    main()
