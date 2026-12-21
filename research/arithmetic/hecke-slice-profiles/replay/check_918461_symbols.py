#!/usr/bin/env python3
"""Upper bound at 431*2131 on relative binary Manin symbols.

Run sage -python check_918461_symbols.py with Sage 10.9 (allow 9 GiB).
We only need the 1-primary space for T_3 on conjugation coinvariants.
"""
from functools import reduce
from math import gcd
from operator import xor

from check_7223_symbols import Composite
from check_431_raises_symbols import fast_primary
from check_59471_symbols import shift


class Half(Composite):
    def __init__(self, q):
        p = 431
        self.ps = p, q
        self.N = p * q
        self.lookup = {l: [0] + [pow(i, -1, l) for i in range(1, l)] for l in self.ps}
        edges = [(s, 1) for s in range(self.N)]
        for d in self.ps:
            for s in range(self.N // d):
                while gcd(s, d) != 1:
                    s += self.N // d
                edges.append((s, d))
        edges.append((1, 0))
        n = (p + 1) * (q + 1)
        self.base = {self.key(c, d): i for i, (c, d) in enumerate(edges)}
        assert n == len(edges) == len(self.base)

        # One generator per joint orbit under S and complex conjugation.
        edge = [min(i, self.idx(-c, d), self.idx(d, c), self.idx(d, -c)) for i, (c, d) in enumerate(edges)]
        R = [self.idx(d, -c - d) for c, d in edges]
        assert all((i != j and R[R[j]] == i for i, j in enumerate(R)))

        # Cancel repeated edges in each triangle before removing duplicate rows.
        rows = set()
        for i, j in enumerate(R):
            a, b, c = sorted([edge[i], edge[j], edge[R[j]]])
            rows.add((c,) if a == b else (a,) if b == c else (a, b, c))
        rows = sorted(rows)
        adj = {e: [] for e in set(edge)}
        for v, row in enumerate(rows):
            for e in row:
                adj[e].append(v)

        # Join any one-ended edge to the extra vertex. Its equation is omitted.
        root = len(rows)
        rows.append([])
        for e, vs in adj.items():
            assert len(vs) <= 2
            if len(vs) == 1:
                rows[root].append(e)
                vs.append(root)

        # Root the spanning forest at that vertex first.
        parent = {}
        order = []
        for v in [root, *range(root)]:
            if v in parent:
                continue
            parent[v] = None
            todo = [v]
            for t in todo:
                for e in rows[t]:
                    a, b = adj[e]
                    w = a + b - t
                    if w not in parent:
                        parent[w] = e
                        todo.append(w)
                        order.append(w)
        self.free = sorted(set(edge) - set(parent.values()))
        assert (len(adj), len(order), len(self.free)) == (230258, 153504, 76754)

        # Every remaining edge is free. Reconstruct the pivots and check all triangles.
        values = {e: 1 << i for i, e in enumerate(self.free)}
        for v in reversed(order):
            e = parent[v]
            values[e] = reduce(xor, (values[a] for a in rows[v] if a != e), 0)
        self.sym = [values[e] for e in edge]
        assert all((self.sym[i] ^ self.sym[j] == self.sym[R[j]] for i, j in enumerate(R)))
        self.paths = []
        for i in self.free:
            c, d = edges[i]
            assert d
            b = 0 if d == 1 else -pow(c, -1, d) % d
            a = (1 + b * c) // d
            assert a * d - b * c == 1 and self.path(a, c) ^ self.path(b, d) == self.sym[i]
            self.paths.append((a, c, b, d))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert all((u**3 - u - 8) % 3 for u in range(3))
    symbols = Half(2131)
    print("Level", symbols.N, "coinvariant dimension", len(symbols.free))
    space = fast_primary(shift(symbols.hecke(3)))
    assert len(space) == 36
    print("Generalized kernel of T_3 + 1 has dimension", len(space))
