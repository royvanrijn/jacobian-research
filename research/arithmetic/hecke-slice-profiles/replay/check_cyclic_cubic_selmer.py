"""Finite checks for HECKE_CYCLIC_CUBIC_SELMER.md, over F4^3 only."""

from itertools import product

# Each adjacent pair of bits encodes a + b*w as a + 2*b, w^2=w+1.
F = range(4)
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
BAR = (0, 1, 3, 2)
V = range(64)
BASIS = [1 << i for i in range(6)]


def coords(v):
    return v & 3, (v >> 2) & 3, v >> 4


def dot(x, y):
    return MUL[x[0]][y[0]] ^ MUL[x[1]][y[1]] ^ MUL[x[2]][y[2]]


def pair(x, y):
    return dot(x, tuple(BAR[t] for t in y)) >> 1


def omega(v):
    return sum(MUL[2][t] << (2*i) for i, t in enumerate(coords(v)))


def independent(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return list(pivots.values())


def matrix(form, basis):
    return sum(form(x, y) << i for i, (x, y) in enumerate(product(basis, repeat=2)))


def rank(m):
    return len(independent((m >> (6*i)) & 63 for i in range(6)))


def hermitian():
    for a, b, c in product(range(2), repeat=3):
        for d, e, f in product(F, repeat=3):
            yield ((a, d, e), (BAR[d], b, f), (BAR[e], BAR[f], c))


def trace_form(h):
    def form(x, y):
        return pair(tuple(dot(row, coords(x)) for row in h), coords(y))
    return form


def commutator(l, r):
    # Evaluate (1) directly on basis vectors.
    a = {x: dot(coords(l), coords(x)) for x in BASIS}
    b = {x: dot(coords(r), coords(x)) for x in BASIS}
    return matrix(lambda x, y: (MUL[a[x]][BAR[b[y]]] ^ MUL[b[x]][BAR[a[y]]]) >> 1, BASIS)


def subspaces():
    # Build every binary subspace by adjoining a vector to a smaller one.
    layer = {frozenset([0]): []}
    while layer:
        yield from layer.items()
        bigger = {}
        for space, basis in layer.items():
            for v in V:
                if v not in space:
                    bigger[space.union(x ^ v for x in space)] = basis + [v]
        layer = bigger


def check():
    forms = {matrix(trace_form(h), BASIS): trace_form(h) for h in hermitian()}
    single = {commutator(l, r) for l, r in product(V, repeat=2)}
    assert len(forms) == 512 and all(rank(m) % 2 == 0 for m in forms)
    assert single == {m for m in forms if rank(m) <= 4}
    generators = [forms[m] for m in independent(single)]
    assert len(generators) == 9
    count = 0
    for space, basis in subspaces():
        core = {v for v in space if omega(v) in space}
        c = len(independent(core)) // 2
        b = len(basis) - 2*c
        actual = len(independent(matrix(form, basis) for form in generators))
        assert actual == c*c + 2*c*b + b*(b-1)//2
        count += 1
    assert count == 2825
    print(len(single), "single commutator forms,", len(forms), "sums,", count, "subspaces")

    # H from the three-prime construction, L=(1,w).
    h = ((0, 2, 1), (3, 0, 3), (1, 2, 1))
    assert h in set(hermitian())
    kernel = {v for v in map(coords, V)
              if tuple(dot(row, v) for row in h) == (BAR[v[0]], BAR[v[1]], 0)}
    assert kernel == {(x, y, x ^ MUL[2][y]) for x, y in product(range(2), repeat=2)}
    plane = [(1, 0, 1), (0, 1, 2)]
    for z in range(2):
        def difference(x, y):
            return pair((MUL[z][BAR[x[0]]], MUL[z][BAR[x[1]]], x[2]), y)
        assert matrix(difference, plane) == 0b0110
    print("Three-prime kernel and hyperbolic restriction passed for both binary coefficients")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    check()
