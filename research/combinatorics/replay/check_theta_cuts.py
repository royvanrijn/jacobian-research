"""Finite controls for THETA_CUTS.md. Run from the root with sage -python."""
from itertools import combinations, product

from sage.all import ZZ
from check_theta_graph import cubic_graph, direct_counts


def triangle():
    r = 17
    labels = (37, 73, 101)
    varying = (7, 43, 67, 71)
    old = (r, *labels)
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in old + varying)
    assert all(p % 4 == 1 for p in old) and all(q % 4 == 3 for q in varying)
    graph = cubic_graph(old)
    assert all(int(graph[i, j]) == int(i == 0) for i, j in combinations(range(4), 2))
    edges = list(combinations(range(3), 2))
    multipliers = [r*labels[i]*labels[j] for i, j in edges]
    counts = direct_counts([m*q for q in varying for m in multipliers])
    rows = [[counts[m*q] for m in multipliers] for q in varying]
    assert rows == [[28, 20, 0], [8, 8, 0], [4, 8, -4], [-24, 20, -12]]
    assert all(c % 4 == 0 for row in rows for c in row)
    cuts = [tuple(c//4 % 2 for c in row) for row in rows]
    assert cuts == [(1, 1, 0), (0, 0, 0), (1, 0, 1), (0, 1, 1)]
    for q, row, cut in zip(varying, rows, cuts):
        print(q, row, cut)
    values = []
    for mask in range(8):
        subset = [e for e in range(3) if mask >> e & 1]
        pairs = sum(all(a[e] == b[e] == 0 for e in subset) for a, b in product(cuts, repeat=2))
        assignments = sum(all(x[edges[e][0]] == x[edges[e][1]] for e in subset)
                          for x in product(range(4), repeat=3))
        assert 4*pairs == assignments == 4**max(1, 3-len(subset))
        values.append((-1)**len(subset)*assignments)
    assert sum(values) == 24
    print("Triangle at Q=4, signed subset counts", values, "proper", sum(values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    triangle()
