"""Exact binary examples for THETA_SELECTION.md, independent of prime data."""

from collections import Counter
from itertools import combinations, product
from math import comb, prod


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def alternating_rows(x, t):
    rows = [0] * t
    for bit, (i, j) in enumerate(combinations(range(t), 2)):
        if (x >> bit) & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return rows


def gaussian(n, j):
    if n < j:
        return 0
    return prod(4**n - 4**i for i in range(j)) // prod(4**j - 4**i for i in range(j))


def fourier(t, ranks):
    h = t // 2
    k = comb(t, 2)
    for j in range(h + 1):
        values = [gaussian(h - r//2, j) for r in ranks]
        for bit in range(k):
            step = 1 << bit
            for i in range(0, 1 << k, 2*step):
                for a in range(i, i + step):
                    b = a + step
                    values[a], values[b] = values[a] + values[b], values[a] - values[b]
        assert values == [gaussian(h - r//2, h - j) << (k - (k//h)*j) for r in ranks]


def trace_matrices(u, indices):
    """Trace of a*x^(2^i)*y for basis a, stored as binary rows."""
    modulus = {3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}[u]
    size = 1 << u

    def times(x, y):
        out = 0
        while y:
            if y & 1:
                out ^= x
            x <<= 1
            if x >= size:
                x ^= modulus
            y >>= 1
        return out

    def frobenius(x, i):
        for _ in range(i):
            x = times(x, x)
        return x

    def trace(x):
        out = 0
        for _ in range(u):
            out ^= x
            x = times(x, x)
        assert out in (0, 1)
        return out

    elements = range(size)
    assert all(len({times(x, y) for y in elements}) == size for x in range(1, size))
    basis = [1 << i for i in range(u)]
    for i, a in product(indices, basis):
        yield i, [sum(trace(times(times(a, frobenius(x, i)), y)) << j
                      for j, y in enumerate(basis)) for x in basis]


def span(generators):
    words = {0}
    for v in generators:
        words |= {w ^ v for w in words}
    return words


def message_sets(t, s):
    h = t // 2
    pairs = list(combinations(range(t), 2))
    # Symmetrizing the middle trace term runs over the half-degree subfield.
    linear = span(sum((((rows[i] >> j) ^ (rows[j] >> i)) & 1) << b
                      for b, (i, j) in enumerate(pairs))
                  for _, rows in trace_matrices(t, range(s+1, h+1)))
    yield "additive", linear, comb(t, 2) - s*t
    if t % 2:
        return
    u = t - 1
    upper = list(combinations(range(u), 2))
    generators = []
    for index, rows in trace_matrices(u, range(h-s)):
        diagonal = sum(((x >> i) & 1) << i for i, x in enumerate(rows)) if index == 0 else 0
        off = sum((((rows[i] >> j) ^ ((rows[j] >> i) if index else 0)) & 1) << b
                  for b, (i, j) in enumerate(upper))
        generators.append(diagonal | (off << u))

    def phi(x):
        diagonal = x & ((1 << u) - 1)
        bits = iter(range(u, u + len(upper)))
        word = 0
        for b, (i, j) in enumerate(pairs):
            di = (diagonal >> i) & 1
            value = di if j == u else ((x >> next(bits)) & 1) ^ (di & (diagonal >> j))
            word |= value << b
        return word

    yield "lifted", {phi(x) for x in span(generators)}, comb(t, 2) - s*u


def check_ranks(t):
    ranks = [rank(alternating_rows(x, t)) for x in range(1 << comb(t, 2))]
    fourier(t, ranks)
    for s in range(1, t//2):
        for name, words, k in message_sets(t, s):
            assert len(words) == 1 << k and 0 in words
            assert (rank(words) == k) == (name == "additive")
            differences = {x ^ y for x, y in combinations(words, 2)}
            assert min(ranks[x] for x in differences) == 2*s+2
            # Adjoining one elementary alternating form must break the constraint.
            corrupted = words | {1}
            assert min(ranks[x ^ y] for x, y in combinations(corrupted, 2)) == 2
            print(f"t={t} s={s} {name} words={len(words)} differences={len(differences)}")
    print(f"t={t} Fourier identity checked on {len(ranks)} forms")


def check_contractions():
    t = 4
    covectors = range(1 << t)
    matrices = [alternating_rows(x, t) for x in range(1 << comb(t, 2))]
    planes = [i for i, rows in enumerate(matrices) if rank(rows) == 2]

    def contract(x, f):
        return sum(((row & f).bit_count() & 1) << i for i, row in enumerate(matrices[x]))

    # Compare all planes with a non-injective list including repeated and zero columns.
    for columns in (planes, [1, 2, 3, 8, 16, 24, 1, 0]):
        assert all(x == 0 or x in planes for x in columns)
        space = span(columns)
        h = rank(columns)
        assert len(space) == 1 << h
        for s in (1, 2):
            histogram = Counter()
            total = 0
            for fs in product(covectors, repeat=s):
                residual = space
                dimension = 0
                changes = []
                for f in fs:
                    dimension += rank(contract(x, f) for x in residual)
                    residual = {x for x in residual if not contract(x, f)}
                    for j in range(t):
                        changes.append(sum(((contract(x, f) >> j) & 1) << i
                                           for i, x in enumerate(columns)))
                assert rank(changes) == dimension == h - (len(residual).bit_length() - 1)
                histogram[dimension] += 1
                active = sum(any((w >> i) & 1 for w in changes) for i in range(len(columns)))
                total += active
            assert total * 4**s == (4**s-1) * sum(map(bool, columns)) * 2**(t*s)
            print(f"h={h} s={s} dimension counts={dict(sorted(histogram.items()))}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for dimension in range(2, 7):
        check_ranks(dimension)
    check_contractions()
