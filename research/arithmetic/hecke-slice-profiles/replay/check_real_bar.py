#!/usr/bin/env python3
"""The first invisible real class at 431. Python 3, no table inputs.

Through simplicial degree four the finite Dold--Kan model is
B(C2) x K(C2,3). Use all simplices, including degenerate ones.
The ordinary coefficient check is separate in check_real_sign_431.py.
"""

from itertools import combinations, product


def simplices(n):
    # The second component records a 3-cocycle on the ordered n-simplex.
    faces = list(combinations(range(n + 1), 4))
    for bars in product(range(2), repeat=n):
        for values in product(range(2), repeat=len(faces)):
            if n < 4 or sum(values) % 2 == 0:
                yield bars, values


def face(simplex, j):
    bars, values = simplex
    n = len(bars)
    vertices = [i for i in range(n + 1) if i != j]
    cocycle = dict(zip(combinations(range(n + 1), 4), values, strict=True))
    return (tuple(sum(bars[a:b]) % 2 for a, b in zip(vertices, vertices[1:])),
            tuple(cocycle[t] for t in combinations(vertices, 4)))


def boundary(simplex, target):
    result = 0
    for j in range(len(simplex[0]) + 1):
        result ^= 1 << target[face(simplex, j)]
    return result


def rank(columns):
    pivots = {}
    for value in columns:
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def combine(columns, chain):
    result = 0
    for i, col in enumerate(columns):
        if (chain >> i) & 1:
            result ^= col
    return result


def check():
    spaces = [list(simplices(n)) for n in range(5)]
    assert list(map(len, spaces)) == [1, 2, 4, 16, 256]
    indices = [{s: i for i, s in enumerate(row)} for row in spaces]
    d = [[0]]
    for n in range(1, 5):
        d.append([boundary(s, indices[n-1]) for s in spaces[n]])
        assert all(combine(d[n-1], col) == 0 for col in d[n])
    dims = [len(spaces[n]) - rank(d[n]) - rank(d[n+1]) for n in range(4)]
    assert dims == [1, 1, 1, 2]

    # In unnormalised chains the normalised bar generator of degree n
    # is the sum of ALL binary strings. The singleton has cubic bit z^3.
    def word(bars, cubic):
        return 1 << indices[3][bars, (cubic,)]

    singleton = 0
    shuffle = 0
    for bars in product(range(2), repeat=3):
        singleton ^= word(bars, int(all(bars)))
        # Each of the three (1,2)-shuffles of singleton generators
        # has zero 3-cocycle component, since the inputs have degree < 3.
        for j in range(3):
            shuffle ^= word(bars[:j] + bars[j+1:] + (bars[j],), 0)
    missing = singleton ^ shuffle
    assert all(combine(d[3], c) == 0 for c in (singleton, shuffle, missing))
    assert rank(d[4] + [shuffle, missing]) == rank(d[4]) + 2
    projection = [1 << indices[3][bars, (0,)] for bars, _ in spaces[3]]
    assert combine(projection, missing) == 0
    assert combine(projection, singleton) == shuffle

    z3 = sum(1 << i for i, (bars, _) in enumerate(spaces[3]) if all(bars))
    u3 = sum(1 << i for i, (_, bits) in enumerate(spaces[3]) if bits[0])

    def evaluate(alpha, chain):
        return (alpha & chain).bit_count() % 2

    for alpha in (z3, u3):
        assert not any(evaluate(alpha, b) for b in d[4])
    matrix = [[evaluate(a, c) for c in (shuffle, missing)] for a in (z3, u3)]
    assert matrix == [[1, 0], [0, 1]]
    print("Homology dimensions", dims, "degree-three pairing", matrix)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
