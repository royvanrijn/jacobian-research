"""Appendix C. Construct all supports and verify all fixed edges they require.

Run 'sage -python pools.py' for lattice counts, or use ordinary Python
with --binary to test the constructions as graphs. Index words by the
low bit first. For example, reading(POOLS[0], 7) gives the fixed primes
for the sum of the first three bits in dimension five.
"""
import argparse
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile

# Dimension, allowed factor bound, constant size, active columns
# after the identity, helper columns, active and helper primes.
POOLS = [
    (5, 8, True, [3, 12],
     [7, 9, 22, 26, 29, 31],
     [13, 73, 257, 281, 509, 1361, 1993],
     [3373, 269, 113, 577, 101, 941]),
    (6, 10, False, [3, 12],
     [25, 30, 38, 43, 48, 53, 63],
     [13, 73, 257, 1049, 2801, 5081, 137, 1993],
     [2341, 2153, 1669, 809, 2789, 1801, 1429]),
    (6, 10, True, [3, 12, 20, 44],
     [25, 31, 37, 43, 50, 58],
     [13, 73, 257, 809, 853, 1481, 2621, 11777, 15233, 26237],
     [1249, 2281, 1277, 941, 4721, 89]),
    (7, 12, True, [3, 12, 115, 17],
     [38, 41, 62, 71, 74, 94, 108, 119, 121],
     [13, 17, 37, 101, 241, 409, 2089, 2837, 5749, 42937, 43201],
     [7549, 1093, 2017, 1049, 4013, 1741, 1609, 317, 1553]),
    (8, 12, True, [3, 12, 48, 192],
     [25, 36, 59, 69, 92, 106, 131, 174, 189, 201, 215, 242],
     [13, 73, 257, 1049, 2801, 5081, 23773, 36821, 137, 1993, 11161, 140473],
     [5557, 19001, 853, 19429, 941, 577, 2753, 2153, 18433, 1093, 13789, 2633]),
    (9, 14, False, [3, 12, 48, 192],
     [280, 295, 305, 332, 341, 354, 387, 413, 425, 446, 458, 479, 486, 500],
     [13, 73, 257, 1049, 2801, 5081, 23773, 36821, 255841, 137, 1993, 11161, 140473],
     [54577, 4597, 13633, 28817, 6101, 1109, 2753, 33037, 17981, 193, 32429, 59513, 30253,
      8377]),
    (9, 14, True, [3, 12, 48, 192],
     [39, 61, 91, 182, 207, 250, 285, 308, 367, 374, 408, 441, 447, 476, 481],
     [13, 73, 257, 281, 509, 829, 4421, 9209, 19373, 31121, 53633, 102929, 187861],
     [19081, 101, 20753, 1321, 42577, 13693, 241, 84713, 2909, 34721, 2557, 9181, 4349,
      2357, 25741]),
    (10, 16, True, [3, 12, 48, 192],
     [311, 356, 395, 433, 489, 537, 638, 696, 717, 722, 768, 814, 838, 867, 919, 988],
     [13, 73, 257, 1049, 2801, 5081, 23773, 36821, 255841, 282973, 137, 1993, 11161,
      140473],
     [27737, 9337, 23021, 25301, 50033, 15601, 73961, 75797, 226337, 77617, 27997, 17489,
      22921, 9613, 80209, 2969]),
    (9, 16, False, [3, 12],
     [102, 120, 146, 190, 213, 239, 325, 346, 364, 375, 388, 423, 447, 462, 497],
     [13, 73, 257, 1049, 2801, 5081, 11161, 50069, 64189, 137, 1993],
     [1669, 8929, 28657, 5309, 12409, 13121, 1877, 24337, 2621, 2593, 25237, 41413, 2281,
      193, 27917]),
    (10, 18, False, [15, 240],
     [58, 91, 185, 317, 421, 483, 564, 611, 687, 690, 711, 847, 892, 920, 937, 989, 1009],
     [13, 73, 137, 829, 1049, 5441, 9137, 9337, 109841, 225353, 941, 10657],
     [72229, 34033, 123433, 45853, 82469, 114157, 7057, 25841, 38453, 17341, 119773, 22721,
      13613, 5009, 47609, 25033, 6421]),
]


def insert(pivots, x):
    while x:
        k = x.bit_length()
        if k not in pivots:
            pivots[k] = x
            return True
        x ^= pivots[k]
    return False


def reading(pool, u):
    """Choose one subset, without querying any helper-helper edge."""
    h, width, constant, extra, helpers, A, B = pool
    assert 0 <= u < 1 << h
    if not u:
        return tuple((A+B)[:width-1])
    c = len(extra)
    X = [1 << i for i in range(h)] + extra
    ax = [i for i, v in enumerate(X) if not (v & u).bit_count() % 2]
    by = [i for i, v in enumerate(helpers) if not (v & u).bit_count() % 2]
    pivots = {}
    omit = {i for i in ax if insert(pivots, X[i])}
    take = {i for i in by if insert(pivots, helpers[i])}
    assert len(pivots) == h-1
    # Maximise the active part of a basis first. Exchange for helpers
    # until the desired size is reached, when a constant size is required.
    wanted = (2*h+c-width)//2
    assert len(omit) >= wanted
    if constant:
        while len(omit) > wanted:
            for i in sorted(omit):
                pivots = {}
                for j in omit-{i}:
                    assert insert(pivots, X[j])
                for j in take:
                    assert insert(pivots, helpers[j])
                new = next((j for j in by if insert(pivots, helpers[j])), None)
                if new is not None:
                    omit.remove(i)
                    take.add(new)
                    break
            else:
                raise AssertionError("Insufficient helper rank")
    return tuple(q for i, q in enumerate(A) if i not in omit) + tuple(B[i] for i in sorted(take))


def targets():
    # No condition on the edges joining two helpers.
    return sorted({3*a*b for _, _, _, _, _, active, helpers in POOLS
                   for a, b in combinations(active+helpers, 2) if a in active})


def count_pairs(forms):
    """Use the exact counter distributed as counts.cpp in the archive."""
    here = Path(__file__).resolve().parent
    src = here/'counts.cpp'
    if not src.exists():
        src = here.parents[1]/'research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp'
    ns = targets()
    rows = [str(len(forms))] + [' '.join(map(str, f)) for f in forms]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'counts'
        subprocess.run(['g++', '-O3', '-std=c++17', str(src), '-o', str(exe)], check=True)
        run = subprocess.run([str(exe)], input='\n'.join(rows+list(map(str, ns)))+'\n',
                             text=True, capture_output=True, check=True)
    values = dict(tuple(map(int, row.split())) for row in run.stdout.splitlines())
    assert sorted(values) == ns and all(a % 2 == 0 for a in values.values())
    return values


def check(pool, counts=None):
    h, width, constant, extra, helpers, A, B = pool
    c = len(extra)
    primes = A+B
    X = [1 << i for i in range(h)] + extra
    d = X+helpers
    assert c % 2 == 0 and len(A) == h+c and len(B) == len(helpers)
    assert len(set(d)) == len(d) == len(set(primes)) == len(primes)
    if counts is not None:
        from sage.all import ZZ
        assert all(ZZ(q).is_prime(proof=True) and q % 4 == 1 and ZZ(q).kronecker(431) == -1
                   for q in primes)
    # Columns of a quotient map with kernel the active evaluation code.
    H = [sum(1 << j for j, v in enumerate(extra) if v >> i & 1) for i in range(h)]
    H += [1 << j for j in range(c)]
    links = [0]*len(primes)
    for i, a in enumerate(A):
        for j in range(i+1, len(primes)):
            if j < h+c:
                edge = sum((H[i] >> k & 1)*(H[j] >> (k ^ 1) & 1) for k in range(c)) % 2
                if counts is not None:
                    assert counts[3*a*primes[j]]//2 % 2 == edge
            elif counts is None:
                edge = d[j] >> i & 1
            else:
                edge = counts[3*a*primes[j]]//2 % 2
            if edge:
                links[i] |= 1 << j
                links[j] |= 1 << i
    for j in range(h+c, len(d)):
        label = 0
        for i in range(h+c):
            if links[j] >> i & 1:
                label ^= d[i]
        assert label == d[j]
    widths = set()
    for u in range(1 << h):
        fixed = reading(pool, u)
        widths.add(len(fixed)+1)
        idx = [primes.index(q) for q in fixed]
        mask = sum(1 << j for j in idx)
        row = sum(((d[j] & u).bit_count() % 2) << j for j in range(h+c))
        assert not row & ~mask
        pivots = {}
        for j in idx:
            assert (links[j] & row).bit_count() % 2 == 0
            insert(pivots, links[j] & mask)
        nullity = len(idx)-len(pivots)
        assert nullity == 1 if u else nullity >= 3
    assert max(widths) == width and (not constant or len(widths) == 1)
    print(f"h={h}, {len(d)} fixed, factors {sorted(widths)}, {1 << h} readings")


def six():
    """Exclude constant width ten on the unique minimal [15,6] code."""
    # Chubenko and Kurz p. 13. Traverse all labelled active subsets.
    d = [9, 37, 53, 19, 59, 15, 63, 34, 28, 1, 2, 4, 8, 16, 32]
    words = [sum(((v & u).bit_count() % 2) << i for i, v in enumerate(d)) for u in range(1, 64)]
    assert all(x & y for x, y in combinations(words, 2))
    def rank(mask):
        pivots = {}
        for i, v in enumerate(d):
            if mask >> i & 1:
                insert(pivots, v)
        return len(pivots)
    for a in range(1 << 15):
        if a.bit_count() < 8 or rank(a) < 6:
            continue
        c = a.bit_count()-6
        for w in words:
            z = a & ~w
            f = 32767 & ~(a | w)
            t = (a & w).bit_count()
            if (t+6-rank(z) > 10 or 2*t-c > 10
                    or c+f.bit_count()+rank(f) < 8):
                break
        else:
            raise AssertionError(a)
    print("All 32768 active subsets excluded in dimension six at constant width ten")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', action='store_true', help='abstract graph only')
    values = None
    if not parser.parse_args().binary:
        from verify import forms
        values = count_pairs(forms())
        print(f"{len(values)} direct counts through index {max(values)}")
    six()
    for item in POOLS:
        check(item, values)
