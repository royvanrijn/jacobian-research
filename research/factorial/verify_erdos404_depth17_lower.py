"""Decode the six physical catalogues in the twelve-layer normalization."""
from array import array
from hashlib import sha256
from pathlib import Path
import sys

P = 257
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
EXCLUDED = sum(1 << i for i in ANCHORS)


def check(valid, error):
    if not valid:
        raise ValueError(error)


def decode(directory, layer, weights):
    start = {11: 1, 12: 1, 7: 5, 8: 5, 3: 9, 4: 9}[layer]
    count = 1_100_000 if layer % 2 else 140_000
    tables = []
    for i in range(0, P, 8):
        col = [0]
        for x in weights[i:i+8]:
            col += [z+x for z in col]
        tables.append(col)
    extra = array("Q")
    out = array('Q')
    guard = P**(11+start)
    with (directory/f'masks{layer}').open() as fp:
        for line in fp:
            m = int(line, 16)
            check(0 <= m < 2**P and not m & EXCLUDED, 'site exclusion')
            total = sum(t[z] for t, z in zip(tables, m.to_bytes(33, 'little'), strict=True))
            h, low = divmod(total, guard)
            check(not low, 'incorrect lower digits')
            out.append(h % P**4)
            if layer in (3, 4):
                extra.append(h % P**5)
            if len(out) == count:
                break
    check(len(out) == count, 'short catalogue')
    if sys.byteorder == 'big':
        out.byteswap()
        extra.byteswap()
    if extra:
        values = extra.tobytes()
        print("fifth", layer, len(extra), sha256(values).hexdigest(), flush=True)
        (directory/f"extra{layer}").write_bytes(values)
    payload = out.tobytes()
    print(layer, count, sha256(payload).hexdigest(), flush=True)
    (directory/f'points{layer}').write_bytes(payload)


def main(directory):
    a = 1
    modulus = P**25
    for layer in range(12, 0, -1):
        weights = [a]
        for i in range(1, P):
            weights.append(weights[-1]*(i-P*layer) % modulus)
        covered = {0}
        for i in ANCHORS:
            value, remainder = divmod(weights[i], P**(12-layer))
            check(not remainder and value % P, 'layer valuation')
            covered |= {(x+value) % P for x in covered}
        check(len(covered) == P, 'ordinary anchors')
        if layer in (3, 4, 7, 8, 11, 12):
            decode(directory, layer, weights)
        a = weights[-1]*(P-P*layer) % modulus


if __name__ == '__main__':
    main(Path(sys.argv[1]))
