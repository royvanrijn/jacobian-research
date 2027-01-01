"""Exact finite checks for PFAFFIAN_DISTANCE.md using only Python integers."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length() - 1
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def rows(m, n):
    result = [0] * n
    for bit, (i, j) in enumerate(combinations(range(n), 2)):
        if m >> bit & 1:
            result[i] |= 1 << j
            result[j] |= 1 << i
    return result


def dot(x, y):
    return (x & y).bit_count() & 1


def wedge(f, g, n):
    return sum((((f >> i & g >> j) ^ (f >> j & g >> i)) & 1) << b
               for b, (i, j) in enumerate(combinations(range(n), 2)))


def walsh(values):
    out = list(values)
    step = 1
    while step < len(out):
        for i in range(0, len(out), 2*step):
            for j in range(i, i + step):
                a, b = out[j], out[j+step]
                out[j], out[j+step] = a+b, a-b
        step *= 2
    return out


def check_scores(n):
    size = 1 << (n*(n-1)//2)
    ranks = [rank(rows(m, n)) for m in range(size)]
    bit = [int(r == n) for r in ranks]
    counts = Counter(wedge(f, g, n) for f, g in product(range(1 << n), repeat=2))
    steps = 1 << (2*n)
    assert walsh(counts[m] for m in range(size)) == [steps >> r for r in ranks]
    # Flip counts from direct rank comparisons. For two steps use self-convolution.
    changes = {d: sum(a ^ bit[m ^ d] for m, a in enumerate(bit)) for d in counts}
    two = Counter()
    for x, cx in counts.items():
        for y, cy in counts.items():
            two[x ^ y] += cx * cy
    square = [v*v for v in walsh(bit)]
    scaled_weight = size*sum(bit)
    flips = [2*(scaled_weight - v) for v in walsh(square)]
    assert all(flips[d] == size*c for d, c in changes.items())
    # Check every rank orbit of the fixed-translation calculation directly.
    for r in set(ranks):
        d = ranks.index(r)
        c = sum(a ^ bit[m ^ d] for m, a in enumerate(bit))
        assert {v for v, j in zip(flips, ranks) if j == r} == {size*c}
    q1 = Fraction(sum(c*counts[d] for d, c in changes.items()), size*steps)
    q2 = Fraction(sum(c*two[d] for d, c in enumerate(flips)), size**2*steps**2)
    p = prod(1-Fraction(1, 1 << i) for i in range(1, n, 2))
    assert Fraction(sum(bit), size) == p
    assert q1 == p*(1-Fraction(1, 1 << n)) and q2 > q1
    assert q2 == 2*sum(Fraction(c, size**2)*(1-Fraction(1, 1 << (2*r)))
                       for c, r in zip(square, ranks))
    print(f"dimension {n}: {size} matrices, P={p}, q1={q1}, q2={q2}")
    return ranks


def check_moments(ranks):
    # In dimension six impose one equation of rank six, then one of rank two.
    z = [1 << (6-r) for r in ranks]
    shifts = [ranks.index(r) for r in (0, 2, 4, 6)]
    for r in (6, 2):
        test = ranks.index(r)
        errors = []
        for d in shifts:
            for i, j in ((1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
                # Equality between the two equal-sized cosets implies equality with full space.
                errors.append(sum((-1 if dot(test, m) else 1)*x**i*z[m ^ d]**j
                                  for m, x in enumerate(z)))
        assert any(errors) == (r == 2)
    print("20 joint moment comparisons at rank six, rank-two negative control detected")


def apply(matrix, x):
    return sum(dot(v, x) << i for i, v in enumerate(matrix))


def check_charts():
    # Build all even test spaces in Y + Y* directly from their points for dim Y=4.
    vectors = range(16)
    bases = [(), (1, 2, 4, 8)]
    bases += [(x, y) for x, y in combinations(range(1, 16), 2) if y < x ^ y]
    tests = set()
    for basis in bases:
        k = len(basis)
        for a in range(1 << (k*(k-1)//2)):
            form = rows(a, k)
            points = set()
            for u in range(1 << k):
                x = 0
                for j, b in enumerate(basis):
                    if u >> j & 1:
                        x ^= b
                points.update(x | y << 4 for y in vectors if apply(basis, y) == apply(form, u))
            assert len(points) == 16
            tests.add(frozenset(points))
    assert len(tests) == 135
    graphs = [frozenset(x | apply(rows(m, 4), x) << 4 for x in vectors) for m in range(64)]
    assert set(graphs) <= tests
    pairs = [(f, g, wedge(f, g, 4)) for f, g in product(vectors, repeat=2)]
    # In lexicographic edge order reversing six bits exchanges opposite edges.
    for m, graph in enumerate(graphs):
        invertible = len(graph.intersection(vectors)) == 1
        for _, _, step in pairs:
            flipped = len(graphs[m ^ step].intersection(vectors)) == 1
            assert (invertible ^ flipped) == dot(step, int(f"{m:06b}"[::-1], 2))

    for mask in (3, 15):
        offset = rows(37, 4)

        def transform(point):
            x = point & 15
            y = (point >> 4) ^ apply(offset, x)
            change = (x ^ y) & mask
            return (x ^ change) | ((y ^ change) << 4)

        transformed = {v: frozenset(map(transform, v)) for v in tests}
        assert set(transformed.values()) == tests
        centre = next(v for v, w in transformed.items() if all(not p & 15 for p in w))
        new = {m: graphs.index(transformed[v]) for m, v in enumerate(graphs)
               if len(v & centre) == 1}
        for v, w in transformed.items():
            assert len({p & 15 for p in w}) * len(v & centre) == 16
        checked = 0
        for m, target in new.items():
            images = [transform(p) & 15 for p in sorted(graphs[m], key=lambda p: p & 15)]
            pullback = {sum(dot(u, images[1 << j]) << j for j in range(4)): u for u in vectors}
            assert len(pullback) == 16
            for f, g, step in pairs:
                if m ^ step in new:
                    assert new[m ^ step] == target ^ wedge(pullback[f], pullback[g], 4)
                    checked += 1
        print(f"centre dimension {mask.bit_count()}: 135 tests, {checked} graph changes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for dimension in (2, 4, 6):
        result = check_scores(dimension)
    check_moments(result)
    check_charts()
