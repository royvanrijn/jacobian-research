"""Finite assertions in FIVE_FLOW_MOMENTS.md. Run under Python 3 with NumPy."""

from itertools import combinations, combinations_with_replacement, islice

import numpy as np


def require(condition):
    if not condition:
        raise AssertionError("finite certificate failed")


def tree(n, edges):
    """DFS orients tree edges down and chords up in a connected simple graph."""
    adj = [[] for _ in range(n)]
    for i, (x, y) in enumerate(edges):
        adj[x].append((y, i))
        adj[y].append((x, i))
    order, parent, orientation = [], {}, [None] * len(edges)

    def visit(x):
        order.append(x)
        for y, i in adj[x]:
            if orientation[i] is None:
                orientation[i] = x, y
                if y not in order:
                    parent[y] = x, i
                    visit(y)

    visit(0)
    require(len(order) == n)
    return order, parent, orientation


def basis(n, edges):
    _, parent, directed = tree(n, edges)
    chords = sorted(set(range(len(edges))) - {i for x, i in parent.values()})
    rows = np.zeros((len(edges), len(chords)), dtype=np.int16)
    for j, i in enumerate(chords):
        x, y = directed[i]
        rows[i, j] = 1
        while x != y:
            x, k = parent[x]
            rows[k, j] = 1
    balance = np.zeros((n, len(chords)), dtype=np.int16)
    for row, (x, y) in zip(rows, directed):
        balance[x] += row
        balance[y] -= row
    require(not balance.any() and rows.any(axis=1).all())
    require(np.array_equal(rows[chords], np.eye(len(chords), dtype=np.int16)))
    return rows


def representatives(rows, q):
    """Fix first chord to 1. Test an edge once all its chords are known."""
    last = [np.flatnonzero(row)[-1] for row in rows]
    points = np.ones((1, 1), dtype=np.int16)
    for j in range(rows.shape[1]):
        if j:
            choices = np.repeat(np.arange(1, q, dtype=np.int16), len(points))
            points = np.column_stack((np.tile(points, (q-1, 1)), choices))
        for i, k in enumerate(last):
            if k != j:
                continue
            if q == 4:
                val = np.bitwise_xor.reduce(points[:, rows[i, :j+1] == 1], axis=1)
            else:
                val = (points @ rows[i, :j+1]) % 5
            points = points[val != 0]
    return points


def rank(a):
    a = (a % 5).astype(np.int16)
    s = 0
    for j in range(a.shape[1]):
        p = np.flatnonzero(a[s:, j])
        if not len(p):
            continue
        i = p[0] + s
        a[[i, s]] = a[[s, i]]
        a[s] = a[s] * pow(int(a[s, j]), -1, 5) % 5
        a[s+1:, j:] = (a[s+1:, j:] - a[s+1:, j:j+1] * a[s, j:]) % 5
        s += 1
    return s


def monomials(points, degree):
    # Powers >= 5 may be included. Their degree-4b moments are zero.
    for t in combinations_with_replacement(range(points.shape[1]), degree):
        yield np.prod(points[:, t], axis=1, dtype=np.int32) % 5


def moment(points, weights, d, i):
    left = np.stack(list(monomials(points, i)))
    right = monomials(points, d-i)
    # Integer products only. Entries before reduction are <= 4116 * 4**3.
    weighted = (left * weights).T.copy()
    blocks = []
    while batch := list(islice(right, 256)):
        blocks.append((np.stack(batch) @ weighted) % 5)
        if i == 2 and rank(np.vstack(blocks)) == len(left):
            return len(left), len(left)  # evaluation rank lies between these
    return rank(np.vstack(blocks)), rank(left.T) if i == 2 else None


def verify(name, n, edges, expected):
    rows = basis(n, edges)
    points = representatives(rows, 5)
    b = rows.shape[1]
    d = 4*b - len(edges)
    require(0 < len(points) <= 4116 and 4 <= d <= 9)
    weights = np.ones(len(points), dtype=np.int32)
    for row in rows:
        weights = weights * (points @ row) % 5
    require(np.all(weights))
    h, evaluation = moment(points, weights, d, 2)
    require((b, d, len(points), h, evaluation) == expected)
    print(name, "rank, D, projective words, h2, evaluation", expected, flush=True)
    if h == b*(b+1)//2:
        first = [1, b, h]  # injectivity through degree two
        for i in range(3, d//2 + 1):
            first.append(moment(points, weights, d, i)[0])
        ranks = [first[min(i, d-i)] for i in range(d+1)]
        print(name, ranks, "sum", sum(ranks), flush=True)
        return first, sum(ranks)


def cut_check(edges, ports):
    n = 26
    order, parent, _ = tree(n, edges)
    subtree = [1 << x for x in range(n)]
    for x in order[:0:-1]:
        subtree[parent[x][0]] |= subtree[x]
    all_bits = (1 << n) - 1
    port_bits = sum(1 << x for x in ports)
    masks = [(1 << x) | (1 << y) for x, y in edges]
    tests = 0
    for k in range(6):
        for changed in combinations(subtree[1:], k):
            shore = 0
            for mask in changed:
                shore ^= mask
            z = sum((shore & m).bit_count() == 1 for m in masks)
            for s in (shore, all_bits ^ shore):
                tests += 1
                p = (s & port_bits).bit_count()
                require(z >= min(p, 6-p))
                if z + p < 6:
                    require(s.bit_count() <= 3)
                    require(not s or sum(s & m == m for m in masks) < s.bit_count())
    print("tree cut tests", tests)
    require(tests == 136812)


def main():
    k33 = [(i, j) for i in range(3) for j in range(3, 6)]
    petersen = [(i, i+5) for i in range(5)]
    petersen += [(a+i, a+(i+s) % 5) for a, s in [(0, 1), (5, 2)] for i in range(5)]
    flower = [(i, i+7*t) for i in range(7) for t in (1, 2, 3)]
    flower += [(a+i, a+(i+1) % k) for a, k in [(7, 7), (14, 14)] for i in range(k)]
    for n, edges in [(10, petersen), (28, flower)]:
        require(len(representatives(basis(n, edges), 4)) == 0)
        print(n, "vertices, no full-support word over the Klein group")
    # Petersen minus 0 stays connected even after any one internal edge deletion.
    block = [(x-1, y-1) for x, y in petersen if x and y]
    for i in range(len(block)):
        tree(9, block[:i] + block[i+1:])

    labels = sorted(set(range(28)) - {7, 17})
    piece = [(labels.index(x), labels.index(y)) for x, y in flower if x in labels and y in labels]
    ports = [0, 8, 13, 3, 16, 18]
    for v, triple in [(7, ports[:3]), (17, ports[3:])]:
        require(sorted(x+y-v for x, y in flower if v in (x, y)) == triple)
    require(len(piece) == len(set(tuple(sorted(e)) for e in piece)) == 36)
    cut_check(piece, [labels.index(x) for x in ports])
    verify("Petersen", 10, petersen, (6, 9, 60, 20, 20))
    require(verify("K33", 6, k33, (4, 7, 15, 10, 10)) == ([1, 4, 10, 14], 58))
    require(verify("H", 26, piece, (11, 8, 4116, 66, 66)) == ([1, 11, 66, 260, 648], 1324))


if __name__ == "__main__":
    main()
