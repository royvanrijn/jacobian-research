"""A 27-prime pool with exactly 14 factors in all 512 readings.

Also verify graph witnesses in dimensions 11 and 12.
Use Python 3.10+ with --binary for a graph certificate. Run under
sage -python without arguments to verify the fixed primes by direct counts.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "unpublished" /
                       "universal-binary-codes"))
import pools

EXTRA = [3, 12, 48, 192]
X = [1 << i for i in range(9)] + EXTRA
Y = [105, 127, 146, 157, 181, 202, 281, 302, 327, 348, 378, 395, 417, 487]
ACTIVE = [13, 73, 257, 281, 509, 829, 4421, 9209, 19373, 31121, 53633,
          102929, 187861]
HELPERS = [13001, 2137, 15973, 12757, 17341, 68329, 2693, 8329, 1061,
           4253, 28697, 7757, 2857, 4357]
POOL = (9, 14, True, EXTRA, Y, ACTIVE, HELPERS)


HIGHER = {
    11: [121, 383, 404, 504, 543, 750, 781, 850, 907, 933, 1130,
         1221, 1237, 1291, 1341, 1503, 1542, 1595, 1633, 1677, 1960],
    12: [277, 366, 438, 663, 806, 859, 941, 1183, 1241, 1355, 1378, 1670,
         2299, 2536, 2570, 2629, 2648, 3324, 3358, 3449, 3543, 3990, 4027],
}


def check_higher(h, helpers):
    """The vertex numbers in this test are abstract labels."""
    p = 2 * (h // 4)
    extra = [3 << (2*i) for i in range(p)]
    active = [1 << i for i in range(h)] + extra
    assert all(0 < x < 1 << h for x in active + helpers)
    for u in range(1, 1 << h):
        pivots = {}
        for x in helpers:
            if (u & x).bit_count() % 2 == 0:
                pools.insert(pivots, x)
        assert len(pivots) >= h-1-p
        for x in active:
            if (u & x).bit_count() % 2 == 0:
                pools.insert(pivots, x)
        assert len(pivots) == h-1
    labels = list(range(len(active) + len(helpers)))
    pools.check((h, 2*h-p, True, extra, helpers,
                 labels[:len(active)], labels[len(active):]))


def rank(columns):
    span = {0}
    for v in columns:
        span |= {w ^ v for w in span}
    return len(span).bit_length() - 1


def check(binary):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ranks = Counter()
    for u in range(1, 512):
        a = [v for v in X if (v & u).bit_count() % 2 == 0]
        b = [v for v in Y if (v & u).bit_count() % 2 == 0]
        assert rank(a + b) == 8 and rank(a) >= 4
        ranks[rank(b)] += 1
    assert ranks == {4: 39, 5: 145, 6: 170, 7: 126, 8: 31}
    print("Helper rank histogram", sorted(ranks.items()))
    counts = None
    if not binary:
        from verify import forms
        # The paper's counter takes its targets from the POOLS list.
        old = pools.POOLS
        pools.POOLS = [POOL]
        try:
            counts = pools.count_pairs(forms())
        finally:
            pools.POOLS = old
        assert len(counts) == 13*12//2 + 13*14
        print(f"{len(counts)} pair counts through index {max(counts)}")
    pools.check(POOL, counts)
    for h, helpers in HIGHER.items():
        check_higher(h, helpers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", action="store_true", help="abstract graph only")
    check(parser.parse_args().binary)
