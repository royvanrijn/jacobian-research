#!/usr/bin/env python3
"""Check the 7223 presentation on relative Manin symbols, without table inputs.

Run with Python 3.12. Uses the binary linear algebra and continued
fraction routine of the prime-level symbol checker. Neither its level
nor any stored factor enters this computation.
"""

from functools import reduce
from itertools import combinations, product
from math import gcd, prod
from operator import xor

from check_59471_symbols import (
    Manin,
    add,
    echelon,
    flat,
    mul,
    primary,
    rank,
    restrict,
    shift,
)


class Composite(Manin):
    def __init__(self, p1=31, p2=233, *others):
        self.ps = (p1, p2, *others)
        assert len(set(self.ps)) == len(self.ps) and min(self.ps) > 2
        self.N = prod(self.ps)
        self.lookup = {p: [0] + [pow(i, -1, p) for i in range(1, p)] for p in self.ps}
        # Disjoint charts, d dividing N, indexed by c mod N/d.
        count = prod(p + 1 for p in self.ps)
        edges = [(s, 1) for s in range(self.N)]
        # By size first, retaining the original two-prime chart order.
        divisors = (prod(t) for n in range(1, len(self.ps)) for t in combinations(self.ps, n))
        for d in divisors:
            for s in range(self.N // d):
                while gcd(s, d) != 1:
                    s += self.N // d
                edges.append((s, d))
        edges.append((1, 0))
        self.base = {self.key(c, d): i for i, (c, d) in enumerate(edges)}
        assert len(edges) == len(self.base) == count
        S = [self.idx(d, -c) for c, d in edges]
        R = [self.idx(d, -c - d) for c, d in edges]
        assert all(
            S[S[i]] == R[R[R[i]]] == i and i not in (R[i], S[i]) for i in range(count)
        )
        edge = [min(i, S[i]) for i in range(count)]
        vertex = [min(i, R[i], R[R[i]]) for i in range(count)]
        faces = {v: (v, R[v], R[R[v]]) for v in set(vertex)}
        order = [0]
        parent = {0: None}
        for v in order:
            for a in faces[v]:
                w = vertex[S[a]]
                if w not in parent:
                    parent[w] = edge[a]
                    order.append(w)
        assert len(order) == len(faces)
        self.free = sorted(set(edge) - set(parent.values()))
        assert len(self.free) == count // 6 + 1
        val = {e: 1 << j for j, e in enumerate(self.free)}
        for v in reversed(order[1:]):
            e = parent[v]
            val[e] = reduce(xor, (val[edge[a]] for a in faces[v] if edge[a] != e))
        self.sym = [val[e] for e in edge]
        assert all(
            self.sym[i] == self.sym[S[i]] == self.sym[R[i]] ^ self.sym[R[R[i]]]
            for i in range(count)
        )
        self.paths = []
        for i in self.free:
            c, d = edges[i]
            assert d
            b = 0 if d == 1 else (-pow(c, -1, d)) % d
            a = (1 + b * c) // d
            assert (
                a * d - b * c == 1 and self.path(a, c) ^ self.path(b, d) == self.sym[i]
            )
            self.paths.append((a, c, b, d))

    def key(self, c, d):
        return tuple(c * self.lookup[p][d % p] % p if d % p else p for p in self.ps)

    def idx(self, c, d):
        return self.base[self.key(c, d)]

    def hecke(self, p):
        def images(a, c):
            return (self.path(p * a, c) if self.N % p else 0) ^ reduce(
                xor, (self.path(a + r * c, p * c) for r in range(p))
            )

        return [images(a, c) ^ images(b, d) for a, c, b, d in self.paths]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    M = Composite()
    B = [1 << i for i in range(1249)]
    dimensions = []
    for p in (3, 7):
        T = restrict(M.hecke(p), B)
        B = mul(B, primary(shift(T)))
        dimensions.append(len(B))
    # The cubic is irreducible modulo both primes, hence both traces are 1.
    assert all((x**3 - x * x - 2 * x - 32) % p for p in (3, 7) for x in range(p))
    assert dimensions == [176, 48]
    print(
        "PASS 7223 relative dimension and primary dimensions", len(M.free), dimensions
    )
    y, t, u, v = [restrict(shift(M.hecke(i)), B) for i in (3, 2, 31, 233)]
    assert all(mul(a, b) == mul(b, a) for a, b in product([y, t, u, v], repeat=2))
    I = [1 << i for i in range(len(B))]
    powers = [I]
    for _ in range(6):
        powers.append(mul(powers[-1], y))
    uv = mul(u, v)
    C = [mul(b, a) for b in [I, u, v] for a in powers[:6]] + [uv, mul(y, uv)]
    A = C + [mul(a, t) for a in powers[:4]]
    assert rank(list(map(flat, C))) == 20 and rank(list(map(flat, A))) == 24
    q, q2 = powers[2], powers[4]
    assert all(not any(a) for a in [powers[6], mul(t, t), mul(u, u), mul(v, v)])
    assert mul(uv, q) == mul(add(u, v), q2)
    assert mul(t, add(u, v)) == add(uv, mul(q, uv))
    assert mul(t, add(q, v)) == add(add(mul(q, u), uv), mul(q2, v))
    print("PASS 7223 ranks 20 and 24, trace and ordinary relations")

    # Work in the operator algebra. Powers here are spaces of products.
    def filtration(gens):
        level = A
        dims = [len(A)]
        for _ in range(8):
            cols = [mul(g, a) for g in gens for a in level]
            basis, _ = echelon(list(map(flat, cols)))
            level = []
            # Select independent original columns, in input order.
            for _, mask in basis.values():
                level.append(cols[mask.bit_length() - 1])
            assert rank(list(map(flat, level))) == len(level)
            dims.append(len(level))
            if not level:
                break
        return dims

    rad = filtration([u, v, t, y])
    J = filtration([add(q, v), add(u, v)])
    assert rad == [24, 23, 19, 14, 9, 5, 2, 0] and J == [24, 16, 8, 4, 0]
    assert rank([flat(mul(q2, a)) for a in [u, v, mul(y, u), mul(y, v)]]) == 4
    print("PASS radical and kernel filtrations", rad, J)


if __name__ == "__main__":
    main()
