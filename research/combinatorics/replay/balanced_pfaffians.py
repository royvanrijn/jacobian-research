"""Exact local checks for THETA_BALANCED_PFAFFIANS.md. No prime search."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from pfaffian_distance import rank, rows, wedge


KERDOCK = (0, 12, 22, 27, 39, 41, 53, 58)


def four_blocks():
    points = range(64)
    ranks = [rank(rows(m, 4)) for m in points]
    bit = [int(r == 4) for r in ranks]
    assert Counter(ranks) == {0: 1, 2: 35, 4: 28}
    assert {x ^ y for x, y in combinations(KERDOCK, 2)} == {m for m in points if bit[m]}

    def distance(m, d, offsets):
        return sum(bit[m ^ a] ^ bit[m ^ a ^ d] for a in offsets)

    for d in points:
        assert {distance(m, d, points) for m in points} == {32 if d else 0}
        histogram = Counter(distance(m, d, KERDOCK) for m in points)
        assert histogram == {0: {0: 64}, 2: {4: 64}, 4: {2: 32, 6: 32}}[ranks[d]]
    # Breaking the set by one point destroys rank-two balance.
    broken = KERDOCK[:-1] + (1,)
    assert any(distance(0, d, broken) != 4 for d in points if ranks[d] == 2)

    steps = Counter(wedge(f, g, 4) for f, g in product(range(16), repeat=2))
    assert sum(count*distance(0, d, KERDOCK) for d, count in steps.items()) == 8*105
    distribution = Counter({0: 1})
    x = F(3, 5)
    for r in (1, 2, 3):
        updated = Counter()
        for a, count in distribution.items():
            for d, multiplicity in steps.items():
                updated[a ^ d] += count*multiplicity
        distribution = updated
        total = 256**r
        assert sum(distribution.values()) == total
        u = F(1, 4**r)
        assert F(distribution[0], total) == (1+35*u+28*u*u)/64
        assert F(sum(n for a, n in distribution.items() if bit[a]), total) == 28*(1-5*u+4*u*u)/64
        if r >= 2:
            moment = sum(count*x**(distance(m, d, KERDOCK)//2)
                         for m in points for d, count in distribution.items()) / (64*total)
            assert moment == {2: F(5219, 12800), 3: F(80879, 204800)}[r]
            assert 2**(4*(r-1))*moment**64 < x**105
    print("4096 four-space pairs per block family, negative control, wedge laws and both rate tests passed")


def six_blocks():
    # Keep two prefix vectors. Translate all six entries on the last four.
    tail = [i for i, (a, b) in enumerate(combinations(range(6), 2)) if a >= 2]
    assert tail == list(range(9, 15))
    table = []
    for prefix in range(512):
        table.append(sum((rank(rows(prefix + (a << 9), 6)) == 6) << a for a in range(64)))
    # Steps without, with one and with two legs on the tail, then a mixed step.
    for d in (1, 2, 1 << 9, wedge(5, 10, 6)):
        low, high = d & 511, d >> 9
        flips = []
        for prefix, before in enumerate(table):
            other = table[prefix ^ low]
            aligned = sum(((other >> (a ^ high)) & 1) << a for a in range(64))
            changes = before ^ aligned
            # Reindexing by each possible starting tail gives the same count.
            flips.append(changes.bit_count())
            assert all(sum((changes >> (a ^ b)) & 1 for a in range(64)) == flips[-1]
                       for b in range(64))
        assert F(sum(flips), 512*64) == F(7, 16)
    p5 = prod(1-F(1, 2**j) for j in range(1, 10, 2))
    assert p5*(1-F(1, 2**11)*F(4, 3)) > F(419, 1000)
    assert F(35, 72)*(1-F(1, 21)-F(1, 16))*F(63, 64) > F(425, 1000)
    assert F(35, 72)*(1-F(1, 16)-F(1, 64)) > F(448, 1000)
    assert 35*419+28*448 > 64*425
    print("512 prefixes x 64 tails x 4 steps in dimension six and numerical bounds passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    four_blocks()
    six_blocks()
