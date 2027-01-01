"""Finite algebra checks for Theorem 7 of ARITHMETIC_INTERLACE.md."""
from collections import Counter
from functools import cache
from itertools import combinations

from check_arithmetic_interlace import rank

vertices = range(5)
edges = list(combinations(vertices, 2))
inertia = [1, 2, 4, 8, 15]
basis = [(i, s) for i in vertices for s in range(16) if s < (s ^ inertia[i])]
supports = edges + list(combinations(vertices, 4))


def edge(i, j):
    return 1 << edges.index(tuple(sorted((i, j))))


@cache
def rows(mask):
    return tuple(sum(1 << j for j in vertices if i != j and mask & edge(i, j))
                 for i in vertices)


def invariants(mask):
    return tuple(x.bit_count() % 2 for x in rows(mask)) + (mask.bit_count() % 2,)


def four_cycle(i, j, k, l):
    return edge(i, j) ^ edge(j, k) ^ edge(k, l) ^ edge(l, i)


def shape(d, e):
    r, s = rank(rows(d)), rank(rows(e))
    a = 16 - 2*r - 2*int(d == e and all(x.bit_count() % 2 == 0 for x in rows(d)))
    c = a + 2*r - 2*s
    return (a, 40-r-a-c-s, c, s)


def inverse(m):
    """Inverse modulo four by row reduction."""
    n = len(m)
    a = [row + [int(i == j) for j in range(n)] for i, row in enumerate(m)]
    for i in range(n):
        k = next(k for k in range(i, n) if a[k][i] % 2)
        a[k], a[i] = a[i], a[k]
        a[i] = [(x*a[i][i]) % 4 for x in a[i]]
        for k in range(n):
            if k != i:
                a[k] = [(x-a[k][i]*y) % 4 for x, y in zip(a[k], a[i])]
    return [row[n:] for row in a]


def differences(blocks):
    return sum(edge(i, j) for i, j in edges if
               sum(m[t.index(i)][t.index(j)] for t, m in blocks.items()
                   if i in t and j in t) % 4 == 2)


def character(t, s):
    return (-1)**sum((s >> i) & 1 for i in t)


def relation(blocks):
    """Direct Fourier inversion of (21) in signed coset bases."""
    h = [[0]*40 for _ in basis]
    for t, u in blocks.items():
        selected = [(k, t.index(i), character(t, s))
                    for k, (i, s) in enumerate(basis) if i in t]
        for k, a, x in selected:
            for l, b, y in selected:
                h[k][l] += x*y*u[a][b]
    assert all(v % 2 == 0 for row in h for v in row)
    return [[v//2 for v in row] for row in h]


def smith(a):
    """Count all five valuations through four by elimination modulo 32."""
    counts = []
    for mod in (32, 16, 8, 4, 2):
        remaining = []
        pivots = {}
        for row in a:
            for i, pivot in pivots.items():
                if row[i] % mod:
                    row = [(x-row[i]*y) % mod for x, y in zip(row, pivot)]
            i = next((i for i, v in enumerate(row) if v % 2), None)
            if i is None:
                remaining.append([x//2 for x in row])
            else:
                scale = pow(row[i], -1, mod)
                pivots[i] = [(scale*x) % mod for x in row]
        counts.append(len(pivots))
        # A pivot found later can still have an even coefficient above it.
        a = []
        for row in remaining:
            for i, pivot in pivots.items():
                if row[i] % (mod//2):
                    row = [(x-row[i]*y) % (mod//2) for x, y in zip(row, pivot)]
            a.append([x for i, x in enumerate(row) if i not in pivots])
    assert not a
    return tuple(counts)


def blocks_for(mask, flips):
    # Arbitrary constant and linear bits. Choose one corner per pair
    # to enforce the prescribed second difference.
    blocks = {t: [[0]*len(t) for _ in t] for t in supports}
    for b, (i, j) in enumerate(edges):
        signs = ((mask*73 + 19*b) >> (b % 6)) & 7
        signs |= ((signs.bit_count() ^ (mask >> b)) & 1) << 3
        for t, m in blocks.items():
            if i in t and j in t:
                a, c = t.index(i), t.index(j)
                change = ((i, j), t) in flips
                m[a][c] = 1 - 2*((signs & 1) ^ change)
                m[c][a] = -m[a][c]
                signs >>= 1
    return blocks


def main():
    # Store a lift of each four-cycle sum. Toggling the same entry
    # on the four-set and its pair preserves R and adds the cycle to S.
    span = {0: set()}
    for i, j in edges:
        for k, l in combinations([v for v in vertices if v not in (i, j)], 2):
            c = four_cycle(i, k, j, l)
            if c not in span:
                pair = (i, j)
                changes = {(pair, pair), (pair, tuple(sorted((i, j, k, l))))}
                span.update({x ^ c: y ^ changes for x, y in span.items()})
    assert set(span) == {m for m in range(1024) if invariants(m) == (0,)*6}
    assert len(span) == 32
    assert smith([[2, 0, 0], [1, 4, 0], [0, 1, 2]]) == (2, 0, 0, 0, 1)
    shapes = Counter()
    for d in range(1024):
        binary = rows(d)
        base = blocks_for(d, set())
        e0 = differences({t: inverse(u) for t, u in base.items()})
        assert d ^ e0 in span
        for v, flips in span.items():
            blocks = blocks_for(d, flips)
            assert differences(blocks) == d
            e = differences({t: inverse(u) for t, u in blocks.items()})
            assert e == e0 ^ v
            counts = shape(d, e)
            assert all(x >= 0 and x % 2 == 0 for x in counts)
            assert sum(i*x for i, x in enumerate(counts, 1)) == 80
            shapes[counts] += 1
            h = relation(blocks)
            assert all((h[a][b] & 1) == ((binary[i] >> j) & 1)
                       for a, (i, _) in enumerate(basis) for b, (j, _) in enumerate(basis))
            actual = smith(h)
            assert actual == (rank(binary),) + counts, (d, e, actual, counts)
    assert set(shapes) == {
        (6, 20, 6, 4), (8, 12, 16, 0), (8, 14, 12, 2), (8, 16, 8, 4),
        (10, 16, 10, 2), (12, 10, 16, 0), (12, 12, 12, 2), (12, 14, 8, 4),
        (14, 12, 14, 0), (16, 10, 12, 2), (16, 12, 8, 4),
    }
    print("Smith checks on matrix pairs", sum(shapes.values()))
    print("multiplicities", sorted(shapes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
