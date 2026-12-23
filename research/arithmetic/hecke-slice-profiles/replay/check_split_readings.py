"""Audit all fixed binary readings on six slots. Python 3.10+, no -O."""

from collections import Counter
from itertools import permutations

PAIRS = [p for p in range(64) if p.bit_count() == 2]
SPLITS = [s for s in range(32) if s.bit_count() == 3]
STARS = [(p, q, 63 ^ p ^ q) for p in PAIRS for q in PAIRS if not p & q]


def kernels():
    level = {frozenset({0})}
    while level:
        yield from level
        level = {w.union(x ^ v for v in w) for w in level
                 for x in range(64) if x.bit_count() % 2 == 0 and x not in w}


def main():
    assert len(STARS) == 90
    images = [[sum(1 << perm[i] for i in range(6) if x >> i & 1)
               for x in range(64)] for perm in permutations(range(6))]
    counts = Counter()
    for w in kernels():
        # Restrict the coefficient matrix to the even six-bit space.
        # The observed pair labels can be represented by cosets of w.
        names = {p: min(p ^ k for k in w) for p in PAIRS}
        fixed = [v for v in images if all((p ^ v[p]) in w for p in PAIRS)]
        recoverable = 0
        for s in SPLITS:
            invariant = all(v[s] in (s, 63 ^ s) for v in fixed)
            positive, negative = set(), set()
            for star in STARS:
                all_cross = all((p & s).bit_count() == 1 for p in star)
                record = tuple(names[p] for p in star)
                (positive if all_cross else negative).add(record)
            assert invariant == positive.isdisjoint(negative)
            recoverable += invariant
        rank = 5 - (len(w).bit_length() - 1)
        counts[rank, recoverable] += 1
    assert counts == {
        (0, 0): 1, (1, 0): 21, (1, 1): 10,
        (2, 0): 30, (2, 1): 80, (2, 2): 45,
        (3, 1): 20, (3, 2): 45, (3, 4): 90,
        (4, 4): 15, (4, 10): 16, (5, 10): 1,
    }
    print("All", sum(counts.values()), "kernels, ten splits and 90 ordered stars")
    for d in range(6):
        print("Rank", d, {n: counts[d, n] for n in range(11) if counts[d, n]})


if __name__ == "__main__":
    main()
