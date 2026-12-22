"""Finite combinatorial checks for HECKE_GROWING_PAIRINGS.md.

These are checks of counting and Boolean polynomial models. They do
not compute a Cassels--Tate bit or test analytic equidistribution.
"""
from collections import Counter
from itertools import combinations, permutations
from math import comb


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def partitions(pool, b, s):
    if b == 0:
        yield ()
        return
    if len(pool) > b * s:
        yield from partitions(pool[1:], b, s)
    for rest in combinations(pool[1:], s - 1):
        block = frozenset((pool[0], *rest))
        unused = tuple(p for p in pool if p not in block)
        for tail in partitions(unused, b - 1, s):
            yield (block, *tail)


def components(vertices, linked):
    vertices = set(vertices)
    while vertices:
        comp = {vertices.pop()}
        todo = list(comp)
        while todo:
            u = todo.pop()
            neighbours = {v for v in vertices if linked(u, v)}
            vertices -= neighbours
            todo.extend(neighbours)
            comp.update(neighbours)
        yield comp


def closed(left, right):
    def group(v):
        return (left, right)[v[0]][v[1]]

    vertices = [(side, i) for side in range(2) for i in range(len(left))]
    for comp in components(vertices, lambda u, v: bool(group(u) & group(v))):
        halves = [tuple(group(v) for v in comp if v[0] == side) for side in range(2)]
        if set().union(*halves[0]) == set().union(*halves[1]):
            assert len(halves[0]) == len(halves[1])
            yield halves


def matched_components(parts, j):
    def linked(u, v):
        return u[0] != v[0] and any(
            all(a & b for a, b in zip(u[1], perm))
            for perm in permutations(v[1])
        )

    vertices = []
    for side in range(2):
        blocks = [b for part in parts for b in part[side]]
        vertices.extend((side, face) for face in combinations(blocks, j))
    return len(list(components(vertices, linked)))


def rows(blocks, monomials, t):
    # Evaluate a homogeneous Boolean form at every block union of size <= t.
    for d in range(1, t + 1):
        for face in combinations(blocks, d):
            support = set().union(*face)
            yield sum(1 << i for i, mon in enumerate(monomials) if mon <= support)


def cost(b, j):
    return sum(comb(b, d) for t in range(2, j + 1) for d in range(1, t + 1))


def overlaps(b, s, n, j):
    pool = tuple(range(n))
    choices = list(partitions(pool, b, s))
    base = choices[0]
    mon = {t: list(map(set, combinations(pool, t))) for t in range(2, j + 1)}
    old = {t: list(rows(base, mon[t], t)) for t in mon}
    assert sum(rank(row) for row in old.values()) == cost(b, j)
    worst = 0
    for other in choices:
        parts = list(closed(base, other))
        c = len(parts)
        a = sum(len(part[0]) for part in parts)
        m = matched_components(parts, j)
        assert m <= comb(c + j - 1, j)
        actual = sum(rank(old[t] + list(rows(other, mon[t], t))) for t in mon)
        loss = 2 * cost(b, j) - actual
        assert 0 <= loss <= m + 2 * (cost(a, j) - comb(a, j))
        worst = max(worst, loss)
    assert worst == cost(b, j)
    print(f"height {j}, blocks {b} x {s}, positions {n}, "
          f"second systems {len(choices)}, max lost bits {worst}")


def graphs():
    n = 6
    edges = list(combinations(range(n), 2))
    edge_id = {e: 1 << i for i, e in enumerate(edges)}
    masks = [(x.bit_count(), sum(edge_id[p] for p in edges
              if all(x & (1 << i) for i in p))) for x in range(1 << n)]
    masks.sort(reverse=True)
    words = Counter()
    histogram = Counter()
    for graph in range(1 << len(edges)):
        histogram[next(d for d, mask in masks if graph & mask == 0)] += 1
        word = tuple(bool(graph & edge_id[0, a]) ^ bool(graph & edge_id[0, b])
                     ^ bool(graph & edge_id[a, b]) for a, b in edges if a)
        words[word] += 1
    assert len(words) == 1 << comb(n - 1, 2)
    assert set(words.values()) == {1 << (n - 1)}
    assert histogram[1] == histogram[6] == 1
    print("labelled graphs at 6, independence numbers", dict(sorted(histogram.items())))


if __name__ == "__main__":
    graphs()
    for args in [(4, 2, 9, 2), (3, 3, 10, 3), (4, 3, 12, 3)]:
        overlaps(*args)
