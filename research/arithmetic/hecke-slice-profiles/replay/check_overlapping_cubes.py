"""Finite Boolean tests for HECKE_OVERLAPPING_CUBES.md.

Run python3 check_overlapping_cubes.py, without -O. No files or prime data
are needed. The simulated integral functions are not arithmetic samples.
"""
from collections import Counter
from itertools import combinations
from math import comb
from random import Random

from check_growing_pairings import rank


def span(rows):
    points = [0]
    for row in rows:
        points += [x ^ row for x in points]
    return points


def monomials(n, t):
    for cols in combinations(range(n), t):
        yield sum(1 << c for c in cols)


def degree_table(values):
    """Integer multilinear coefficients on the binary cube."""
    result = list(values)
    step = 1
    while step < len(result):
        for i in range(len(result)):
            if i & step:
                result[i] -= result[i ^ step]
        step *= 2
    return result


def integral_tests(rng):
    # The affine directions may involve cancelling coordinates.
    counts = Counter()
    for j in range(2, 6):
        for trial in range(64):
            n = 6
            universe = range(1 << n)
            c = [rng.randrange(1 << (j + 2)) for _ in universe]
            a = [-2 * sum(c[g] for g in universe if (x & g).bit_count() % 2)
                 for x in universe]
            # We normalise the character sum by subtracting its value at zero.
            dirs = []
            dimension = 1 + trial % 5
            while len(dirs) < dimension:
                v = rng.choice(universe)
                if v not in span(dirs):
                    dirs.append(v)
            plane = span(dirs)
            base = rng.choice(universe)
            diff = degree_table([a[x ^ base] for x in plane])
            assert all(v % (1 << i.bit_count()) == 0 for i, v in enumerate(diff))
            for x in universe:
                direct = all((a[x ^ u] - a[u]) % (1 << (j + 1)) == 0
                             for u in plane)
                passed = True
                for i in range(1 << len(dirs)):
                    m = j - i.bit_count()
                    if m <= 0:
                        continue
                    terms = [g for g in universe if all(
                        (g & v).bit_count() % 2 for l, v in enumerate(dirs)
                        if (i >> l) & 1)]
                    s = sum(c[g] for g in terms if (g & x).bit_count() % 2)
                    z = (1 << m) - 1
                    passed &= bool(comb(z + s, z) % 2)
                    if not passed:
                        break
                assert direct == bool(passed)
                counts[j] += 1
    return dict(counts)


def fibre_tests():
    cases = 0
    for d in range(1, 8):
        for t in range(1, min(5, d) + 1):
            # All choices of independent forms are equivalent to this fibre.
            fibre = (1 << t) - 1
            keep = sum(1 << x for x in range(1 << d) if (x & fibre) != fibre)
            cols = []
            for degree in range(1, t + 1):
                cols.extend(sum(1 << x for x in range(1 << d) if x & mask == mask)
                            for mask in monomials(d, degree))
                assert rank(v & keep for v in cols) == len(cols) - (degree == t)
                cases += 1
    return cases


def pair_tests(rng):
    # Use direct truth tables, even when both restrictions are dependent.
    counts = Counter()
    d, n = 5, 24
    for i in range(360):
        shared = i % (d + 1)
        near = (i // (d + 1)) % (d + 1 - shared)

        def word():
            return rng.getrandbits(n)

        left = [word() for _ in range(d)]
        right = left[:shared]
        right += [left[shared + l] ^ (1 << l) for l in range(near)]
        right += [word() for _ in range(d - len(right))]
        points = span(left) + span(right)
        merged = span(left + right)
        columns = [sum(1 << l for l, x in enumerate(points) if x >> p & 1)
                   for p in range(n)]
        for t in (2, 3, 4):
            short = [x for x in merged if x.bit_count() < t]
            b = rank(short)
            if min(rank(rows + short) for rows in (left, right)) != d + b:
                continue
            a = 2 * d - rank(left + right) + b
            assert a == rank(l for l, x in enumerate(merged) if x.bit_count() < t)

            def m(z):
                return sum(comb(z, s) for s in range(1, t + 1))

            def full_products():
                for indices in combinations(range(n), t):
                    p = -1
                    for l in indices:
                        p &= columns[l]
                    yield p

            r = rank(full_products())
            assert r >= 2 * m(d) - m(a)
            if b == 0:
                assert r == 2 * m(d) - m(a)
            counts[t, b > 0] += 1
    assert len(counts) == 6 and all(v > 0 for v in counts.values())
    return dict(sorted(counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    rng = Random(431)
    print("Coset tests by height", integral_tests(rng))
    print("Fibre restriction ranks", fibre_tests())
    print("Pair ranks by height and presence of short words", pair_tests(rng))
