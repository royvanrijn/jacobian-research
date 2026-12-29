#!/usr/bin/env python3
"""Finite checks for THETA_UNIVERSAL_POOLS.md. Run with sage -python."""
from itertools import combinations
from math import prod

from sage.all import GF, ZZ, matrix
from check_theta_graph import cubic_graph, direct_counts, index

DATA = (37, 73, 233)
THREE = (DATA, (37,), (73,), (37, 73, 17), (233,), (37, 233, 13),
         (73, 233, 193), (37, 73, 233, 13, 17))
Q3 = (191, 7, 31, 103, 43, 127, 79, 107)
TABLE = (
    (-16, -4, 4, 16, 0, 24, -40, 96),
    (-64, -2, 0, 28, -4, 4, 40, 24),
    (40, -4, -2, -60, -12, 40, -20, 40),
    (16, 2, 2, -8, -8, 36, 20, -64),
    (-24, 0, 0, 8, -2, 4, -68, -104),
    (40, -2, 4, -28, -2, 40, -28, -64),
    (-312, 4, 2, 20, -6, -4, 192, -16),
    (16, -2, -14, -8, 2, 16, -72, -216),
)

LEFT = (101, 257, 317)
RIGHT = (577, 557, 617)
HELP = (233, 421, 181)
FOUR = LEFT + RIGHT + HELP
# Lexicographic order on the two differences from the first vertex per triple.
Q4 = (487, 131, 331, 103, 167, 43, 239, 191, 83, 7, 199, 499, 383, 79, 47, 31)


def cofactor_row(graph, support):
    """Row of the moving adjacency column, in the coordinates of the pool."""
    row = 0
    for i in support:
        rest = [j for j in support if j != i]
        if not rest or graph.matrix_from_rows_and_columns(rest, rest).det():
            row |= 1 << i
    return row


def verify_small_dimensions():
    # Dimension one, a triple with an edge and the independent triple.
    edge = matrix(GF(2), 4, 4, lambda i, j: {i, j} == {0, 3})
    assert cofactor_row(edge, (0, 1, 2)) == 0
    assert cofactor_row(edge, (0, 1, 3)) == 2
    # Dimension two. A star with three leaves gives all four rows at width four.
    star = matrix(GF(2), 4, 4, lambda i, j: (i == 3) != (j == 3))
    assert {cofactor_row(star, s) for s in combinations(range(4), 3)} == {0, 3, 5, 6}
    # Dimension three. The six distinct columns omit 111 and 001 is repeated.
    cols = (1, 2, 3, 4, 5, 6, 1)
    G = matrix(GF(2), 3, 7, lambda i, j: (cols[j] >> i) & 1)
    H = G.right_kernel_matrix()
    J = matrix(GF(2), 4, 4, lambda i, j: j == (i ^ 1))
    graph = H.transpose() * J * H
    assert graph.rank() == 4 and G * graph == 0
    wanted = {sum(int(b) << i for i, b in enumerate(v)) for v in G.row_space()}
    assert {cofactor_row(graph, s) for s in combinations(range(7), 5)} >= wanted
    print("Fixed factor counts for h=1,2,3, including the zero row")


def check_three():
    pool = DATA + (17, 13, 193)
    graph = check_vertices(pool, Q3)
    assert graph[:3, :3] == 0
    assert graph[:3, 3:6] == matrix(GF(2), [[1, 1, 0], [1, 0, 1], [0, 1, 1]])
    for v, subset in enumerate(THREE):
        assert cofactor_row(graph, [pool.index(p) for p in subset]) == v
    targets = [prod(s) * q for q in Q3 for s in THREE]
    assert len(set(targets)) == 64 and max(targets) == 26564775263
    values = direct_counts(targets)
    for x, q in enumerate(Q3):
        row = tuple(values[prod(s) * q] for s in THREE)
        assert row == TABLE[x]
        for v, (s, c) in enumerate(zip(THREE, row)):
            scale = 2 ** ((len(s) + 1) // 2)
            assert c % (2 * scale) == scale * ((x & v).bit_count() % 2)
    print("h=3, all 64 queried coefficients by direct lattice counts")


def check_vertices(pool, moving):
    V = pool + moving
    assert len(set(V)) == len(V)
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in V)
    assert all(p % 4 == 1 for p in pool) and all(q % 4 == 3 for q in moving)
    return cubic_graph(V)


def check_four():
    graph = check_vertices(FOUR, Q4)
    V = FOUR + Q4
    pairs = list(combinations(range(len(V)), 2))
    norms = [index((V[i], V[j])) for i, j in pairs]
    counts = direct_counts(norms)
    for (i, j), n in zip(pairs, norms):
        assert counts[n] % 4 == 2 * int(graph[i, j])
    assert graph[:3, :3] == graph[3:6, 3:6] == 0
    assert all(graph[i, j] == 1 for i in range(3) for j in range(3, 6))
    for j in range(3):
        assert all(graph[i, 6+j] == (i % 3 == j) for i in range(6))
    # A row mask consists of two triples of even parity.
    wanted = {a + 8*b for a in (0, 3, 5, 6) for b in (0, 3, 5, 6)}
    rows = {}
    for support in combinations(range(9), 5):
        row = cofactor_row(graph, support)
        if row in wanted:
            rows.setdefault(row, support)
    assert set(rows) == wanted
    for pos, q in enumerate(Q4):
        col = 9 + pos
        bits = [int(graph[i, col] + graph[i+j, col]) for i in (0, 3) for j in (1, 2)]
        assert int("".join(map(str, bits)), 2) == pos
        for row, support in rows.items():
            block = list(support) + [col]
            det = graph.matrix_from_rows_and_columns(block, block).det()
            expected = sum(int(graph[i, col]) for i in range(6) if row >> i & 1) % 2
            assert int(det) == expected
    # In order 1, 2, 3, 4, 123, 124, 134 select seven of the sixteen readings.
    linear = (3, 5, 24, 40)
    a, b, c, d = linear
    columns = linear + (a ^ b ^ c, a ^ b ^ d, a ^ c ^ d)
    words = []
    for pos in range(16):
        col = 9 + pos
        bits = []
        for mask in columns:
            block = list(rows[mask]) + [col]
            bits.append(int(graph.matrix_from_rows_and_columns(block, block).det()))
        words.append(tuple(bits))
    assert len(set(words)) == 16
    assert sorted(map(sum, words)) == [0] + [3]*7 + [4]*7 + [7]
    print("h=4, 300 direct pair counts and 256 six-vertex determinants")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify_small_dimensions()
    check_four()
    check_three()
