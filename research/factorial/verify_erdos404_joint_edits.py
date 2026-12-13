"""One physical insertion or removal alongside a depth-eighteen payment."""

from collections import Counter
import lzma
from pathlib import Path
import sys

from verify_erdos404_joint_payment import (
    ANCHORS, P, TARGET, decode, evaluator, require, values,
)

WIDTH = 8*P
ALL = (1 << WIDTH) - 1
BOTH = (1 << (2*WIDTH)) - 1


def threshold(words, minimum):
    """For each column mark whether at least minimum of its bits are one."""
    # Add the words in parallel, carrying into the next bit of each count.
    # After processing bit i, good compares the two low i+1 bit strings.
    good = BOTH
    while words or minimum:
        carries = []
        while len(words) >= 3:
            a, b, c = words.pop(), words.pop(), words.pop()
            t = a ^ b
            words.append(t ^ c)
            carries.append((a & b) | (t & c))
        if len(words) == 2:
            a, b = words
            carries.append(a & b)
            digit = a ^ b
        else:
            digit = words[0] if words else 0
        if minimum & 1:
            good &= digit
        else:
            good |= digit
        words = carries
        minimum >>= 1
    return good


def legal_edits(masks, weights):
    evaluate = evaluator(weights)
    rows = [[] for _ in range(P)]
    for mask in masks:
        x, derivative = evaluate(mask)
        z = x // P**21 % P
        require(x % P**28 == TARGET + z*P**21 and derivative % P**2 == 0,
                "wrong payment or derivative guard")
        # A zero allows insertion. A one allows removal.
        rows[z].append((x // P**28, derivative // P**2, (mask << WIDTH) | (ALL ^ mask)))
    stable = BOTH
    for row in rows:
        for v in range(P):
            by_digit = [0]*P
            for y, slope, edits in row:
                by_digit[(y+v*slope) % P] |= edits
            stable &= threshold([word for word in by_digit if word], 116)
    return stable & ALL, stable >> WIDTH


def lower_payments(directory, plus, minus):
    path = Path(__file__).with_name("erdos404_joint_lower_indices.bin.xz")
    records = lzma.decompress(path.read_bytes())
    require(len(records) == 2*P**2*20, "length of lower payment table")
    # Through precision 18, N can be specialized to zero.
    modulus = P**18
    w = [1]
    for i in range(1, 12*P):
        w.append(w[-1]*(i-12*P) % modulus)
    pools = []
    for layer, size in ((11, 2010233), (12, 145159)):
        with (directory / f"masks{layer}").open("rb") as stream:
            pool = sorted(int(line, 16) for line in stream)
        require(len(pool) == size, "lower list size")
        pools.append(pool)
    forbidden = sum(1 << i for i in ANCHORS)

    def sites(mask, start):
        require(0 <= mask < 1 << P and not mask & forbidden, "lower sites")
        return sum(w[start+i] for i in range(P) if mask >> i & 1)

    anchor_table = []
    for j in range(12):
        sums = [0]
        for i in ANCHORS:
            sums += [a+w[j*P+i] for a in sums]
        anchor_table.append(sums)

    for part, low in enumerate((0, P**16-1)):
        used = Counter()
        for digit_pair in range(P**2):
            pos = 20*(part*P**2+digit_pair)
            code = int.from_bytes(records[pos:pos+20], "little")
            code, i = divmod(code, 1 << 21)
            code, j = divmod(code, 1 << 18)
            code, signed = divmod(code, 1 << 13)
            signed -= WIDTH
            used[signed] += 1
            total = sites(pools[0][i], P) + sites(pools[1][j], 0)
            for block in anchor_table:
                code, bits = divmod(code, 512)
                total += block[bits]
            if signed:
                k = abs(signed)-1
                bits = plus if signed > 0 else minus
                require(k < WIDTH and bits >> k & 1, "illegal edit")
                total += w[2*P+k] * (1 if signed > 0 else -1)
            require((total+TARGET) % modulus == low+digit_pair*P**16,
                    f"mismatched payment at {(part, digit_pair)}")
        require(set(used) <= {0, -1, -2, 3, -3}, "edit outside the first three sites")
        print("first sixteen", low, "verified pairs", sum(used.values()), "edits", dict(used))


def verify(directory):
    masks = decode(directory)
    weights = values()
    plus, minus = legal_edits(masks, weights)
    # Anchor offsets are always zero. They are reserved, so exclude them.
    anchors = sum(1 << (k*P+i) for k in range(8) for i in ANCHORS)
    plus &= ~anchors
    require(not minus & anchors, "occupied anchor")
    counts = [s.bit_count() for s in (plus, minus, plus & minus, plus | minus)]
    require(counts == [1350, 1383, 899, 1834], "edit counts")
    shifts = {0}
    lower = []
    units = [1]
    for i in range(1, P):
        units.append(i*units[-1] % P)
    pairs = [(9, 43), (143, 234), (4, 43), (4, 43),
             (4, 234), (4, 43), (4, 43), (4, 43)]
    for j, pair in enumerate(pairs):
        available = {0}
        for i in range(P):
            k = j*P+i
            for sign, bits in ((1, plus), (-1, minus)):
                if bits >> k & 1:
                    shifts.add(sign*weights[k][0] % P**12)
                    available.add(sign*units[i] % P)
        lower.append(len(available))
        for i in pair:
            require(i in ANCHORS, "wrong offset")
            available |= {(x+units[i]) % P for x in available}
        require(len(available) == P, f"digit missing in layer {10-j}")
    require(lower == [189, 178, 192, 182, 185, 176, 183, 195], "local supports")
    require(len(shifts) == 2734, "overlap modulo p^12")
    print("insertions, removals, intersection, union", counts)
    print("layer support sizes from 10 down to 3", lower)
    print("shifts modulo p^12", len(shifts), "labels modulo p^25", len(shifts)*P)
    lower_payments(directory, plus, minus)


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
