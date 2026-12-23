"""One period of the snarks forcing ten independent cycle witnesses.

Python 3.10+, no external data. Edge and matching indices are zero-based.
"""
from itertools import combinations, permutations

from check_petersen_splits import graph, SEPARATE
from check_snark_transfer import P
from check_split_rank import (
    W, SPLITS, check_stars, complement_rows, echelon, reduce_mod, relations,
    solutions, span, witness_data,
)

# The closed 34-vertex graph, grouped by the two matching slots of an edge.
J = {
    3: [(5, 2), (0, 3), (4, 1)],
    5: [(31, 30), (9, 8), (10, 6), (7, 11)],
    6: [(17, 33), (14, 13), (12, 32), (15, 16)],
    9: [(13, 18), (33, 21), (32, 19), (12, 20)],
    10: [(7, 25), (22, 24), (6, 23)],
    12: [(27, 28), (29, 1), (0, 26)],
    17: [(15, 22), (26, 27), (23, 14)],
    18: [(19, 9), (28, 8), (29, 18)],
    20: [(20, 24), (3, 25), (2, 21)],
    24: [(10, 16), (11, 17), (4, 31), (30, 5)],
    33: [(28, 29), (24, 25), (17, 16)],
    34: [(30, 11), (21, 27), (10, 20), (26, 31)],
    36: [(4, 22), (23, 19), (5, 18)],
    40: [(3, 8), (9, 2), (14, 15)],
    48: [(1, 12), (0, 32), (13, 33), (7, 6)],
}
S_LABELS = [
    9, 9, 9, 48, 48, 6, 6, 9, 9, 48, 6, 6, 6, 48, 9, 9, 48, 6, 48, 9, 48, 6, 17, 17, 40,
    40, 40, 6, 6, 17, 17, 34, 5, 20, 24, 18, 10, 3, 33, 36, 12, 40, 6, 9, 48, 40, 17, 9, 6, 6,
    48, 17, 17, 9, 40, 6, 6, 6, 9, 40, 48, 6, 6, 6, 17, 9, 40, 48, 40, 17, 6, 48, 48, 6, 6,
]
Y_LABELS = [6, 48, 3, 20, 33, 24, 9, 12, 40, 10, 34, 18, 17, 5, 36]
X_PORTS = ((2, 3), (0, 4))


def open_edges(edges, labels, i, j):
    keep = [k for k in range(len(edges)) if k not in (i, j)]
    return ([edges[k] for k in keep], [labels[k] for k in keep],
            (edges[i], edges[j]), (labels[i], labels[j]))


def pieces():
    edges = list(graph(False))

    def relabel(p):  # swap slots 2 and 5 in one-based notation
        return p ^ 18 if p & 18 in (2, 16) else p

    yield open_edges(edges, list(map(relabel, SEPARATE[0])), 59, 7)
    yield W, [17, 40, 40, 6, 17, 17, 17, 6, 40, 40], X_PORTS, (6, 6)
    ports = tuple(tuple(a ^ b ^ v for a, b in edges
                        if v in (a, b) and {a, b} != {0, 1}) for v in (0, 1))
    assert ports == ((5, 19), (2, 6))
    yield [e for e in edges if min(e) >= 2], S_LABELS[:-2], ports, tuple(S_LABELS[-2:])
    yield W, [9, 48, 48, 6, 9, 9, 9, 6, 48, 48], X_PORTS, (6, 6)
    yield open_edges(P, Y_LABELS, 0, 2)
    js, labels = zip(*[(e, t) for t, es in J.items() for e in es])
    rows, affine, quotient = witness_data(js, labels)
    assert relations(quotient) == [0]
    assert [len(d) for _, d in affine] == [0]*4 + [2] + [0]*5
    assert len(echelon(rows + [d for _, ds in affine for d in ds])) == 7
    print("J, ten independent after all shifts. Direction dimensions",
          [len(d) for _, d in affine])
    yield open_edges(js, labels, 1, 3)


def connected(adj):
    seen = {0}
    todo = [0]
    while todo:
        for v in adj[todo.pop()] - seen:
            seen.add(v)
            todo.append(v)
    return len(seen) == len(adj)


def geometry(edges, ports, n):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        assert a != b and a not in adj[b]
        adj[a].add(b)
        adj[b].add(a)
    for a, b in edges:
        assert not adj[a] & adj[b]  # no triangle
        adj[a].remove(b)
        adj[b].remove(a)
        assert connected(adj)
        adj[a].add(b)
        adj[b].add(a)
    for a, b in combinations(range(n), 2):
        assert len(adj[a] & adj[b]) <= 1  # no square
    assert len(set(sum(ports, ()))) == 4
    for a, b in ports:
        assert a not in adj[b]
        adj[a].add(n)
        adj[b].add(n)
    assert all(len(row) == 3 for row in adj)
    # Outside is one extra vertex. Exclude every non-star triple cut.
    adj.append(set(sum(ports, ())))
    all_edges = edges + [(u, n) for u in adj[n]]
    stars = {frozenset(i for i, e in enumerate(all_edges) if v in e) for v in range(n)}
    for triple in combinations(range(len(all_edges)), 3):
        if frozenset(triple) in stars:
            continue
        for i in triple:
            a, b = all_edges[i]
            adj[a].remove(b)
            adj[b].remove(a)
        assert connected(adj)
        for i in triple:
            a, b = all_edges[i]
            adj[a].add(b)
            adj[b].add(a)


def check_petersen_boundary():
    stars = [tuple(i for i, e in enumerate(P) if v in e) for v in range(10)]
    triples = [t for star in stars for t in permutations(star)]
    edges = W + [(u,) for u in sum(X_PORTS, ())]
    ids = [[i for i, e in enumerate(edges) if v in e] for v in range(8)]
    words = set()

    def extend(todo, labels):
        if not todo:
            words.add(tuple(labels[i] for i in range(10, 14)))
            return
        v = max(todo, key=lambda w: sum(i in labels for i in ids[w]))
        for triple in triples:
            if all(labels.get(i, a) == a for i, a in zip(ids[v], triple)):
                extend(todo - {v}, {**labels, **dict(zip(ids[v], triple))})

    extend(set(range(8)), {})
    assert len(words) == 315
    for a, b, c, d in words:
        assert (a == b) == (c == d)
        if a != b:
            assert set(P[a]) & set(P[b]) and set(P[c]) & set(P[d])
    # Six matching masks indexed by Petersen edges, for the parity argument.
    assert len(set(Y_LABELS)) == 15
    check_stars(P, Y_LABELS)


def local_cost(es, ts, pairs, masks):
    """Keep row coefficients common. Relax the directions separately on each closure."""
    closed = list(es) + list(pairs)
    assert len({frozenset(e) for e in closed}) == len(closed)
    labels = list(ts) + list(masks)
    check_stars(closed, labels)
    tests = [solutions(closed, labels, s) for s in SPLITS]
    basis = echelon(d for _, ds in tests for d in ds)
    words = complement_rows(labels)[:5] + [x for x, _ in tests]
    image = span([reduce_mod(x, basis) for x in words])
    if len(basis) > 10:
        # A nonempty cycle on a simple graph has at least three edges.
        return [3 if x else 0 for x in image]
    shifts = span(basis)
    distance = {x: min((x ^ v).bit_count() for v in shifts) for x in set(image)}
    return [distance[x] for x in image]


def period():
    ports, edges, labels, tags = [], [], [], []
    costs = [0]*(1 << 15)
    nine = [2, 5, 30, 11, 7, 25, 3, 8, 9]
    target = 0
    offset = 0
    for es, ts, pairs, masks in pieces():
        costs = [x+y for x, y in zip(costs, local_cost(es, ts, pairs, masks), strict=True)]
        if len(ports) == 5:
            ids = [frozenset(e) for e in es]
            for a, b in zip(nine, nine[1:]+nine[:1]):
                target |= 1 << (len(edges) + ids.index(frozenset((a, b))))
        vertices = sorted(set(sum(es, ())))
        v = {u: j for j, u in enumerate(vertices)}
        local = [(v[a], v[b]) for a, b in es]
        ends = tuple(tuple(v[u] for u in side) for side in pairs)
        geometry(local, ends, len(v))
        ports.append(tuple(tuple(offset + u for u in side) for side in ends))
        tags.append(masks)
        edges.extend((a + offset, b + offset) for a, b in local)
        labels.extend(ts)
        offset += len(v)
    assert offset == 162
    assert min(costs[32:]) == 9
    for i in range(len(ports)):
        assert tags[i-1][1] == tags[i][0]
        edges.extend(zip(ports[i-1][1], ports[i][0]))
        labels.extend([tags[i][0]]*2)
    assert len(edges) == len(labels) == 243
    check_stars(edges, labels)
    assert [m[0] for m in tags] == [5, 6, 6, 6, 6, 3]
    assert target.bit_count() == 9
    residual = target ^ span(complement_rows(labels)[:5])[25]
    shifts = []
    for split in SPLITS:
        z, kernel = solutions(edges, labels, split)
        if split in (7, 14, 22, 25):
            residual ^= z
            shifts.extend(kernel)
        parity = [0]*offset
        for i, ((a, b), p) in enumerate(zip(edges, labels)):
            bit = z >> i & 1
            if (p & split) in (0, p):
                assert bit == int(not (p & split))
            parity[a] ^= bit
            parity[b] ^= bit
        assert not any(parity)
    assert reduce_mod(residual, echelon(shifts)) == 0
    print("Minimum weight modulo all directions is nine, attained on four splits")
    print("162 vertices, all ten restrictions lift. Seam labels",
          [mask[0] for mask in tags])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_petersen_boundary()
    period()
