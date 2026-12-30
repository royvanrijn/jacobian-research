"""Exact interval switches and dyadic transfer checks. CPython 3.12."""
from collections import Counter
from itertools import product
from math import gcd

from check_pairing_planar import (BASIS, apply, canonical, matrices, multiply,
                                  states, strip, words)


def pairings(cuts):
    """All noncrossing perfect pairings, cut i just before position i."""
    if not cuts:
        yield ()
    for i in range(1, len(cuts), 2):
        for left in pairings(cuts[1:i]):
            for right in pairings(cuts[i+1:]):
                yield ((cuts[0], cuts[i]),) + left + right


def reduce_vector(v, rows):
    result = 0
    while v:
        bit = v & -v
        i = bit.bit_length()-1
        if i in rows:
            v ^= rows[i]
        else:
            result |= bit
            v ^= bit
    return result


def add_row(v, rows):
    v = reduce_vector(v, rows)
    if v:
        rows[(v & -v).bit_length()-1] = v


def orthogonal(rows, coordinates):
    """Given echelon rows, back substitute for one free coordinate at a time."""
    pivots = sorted(rows, reverse=True)
    for j in sorted(set(coordinates)-rows.keys()):
        z = 1 << j
        for i in pivots:
            if (rows[i] & z).bit_count() % 2:
                z |= 1 << i
        yield z


def bits(m):
    while m:
        yield (m & -m).bit_length()-1
        m &= m-1


def check_rim(n):
    k = n+1
    legal = [w for w in words(k, 4) if w[1] != w[-1]]
    old = [canonical(w[1:]) for w in legal]
    index = {w: i for i, w in enumerate(legal)}
    dead = {i for i, x in enumerate(old) if 3 not in x}
    eqs = {i: 1 << i for i in dead}
    equal = [{i} for i in range(len(legal))]
    for tail in product(range(2), repeat=k-1):
        bit = (0,)+tail
        cuts = tuple(i for i in range(k) if bit[i-1] != bit[i])
        if not cuts:
            continue
        coordinates = set()
        columns = {}
        supports = set()
        # The low bit alternates inside a run. At the start of a run it is free.
        for lows in product(range(2), repeat=len(cuts)):
            w = [2*b for b in bit]
            for i, a in zip(cuts, lows):
                w[i] += a
            for i in range(cuts[0], cuts[0]+k):
                if i % k not in cuts:
                    w[i % k] = w[(i-1) % k] ^ 1
            j = index.get(canonical(w))
            if j is None or j in coordinates or j in dead:
                continue
            coordinates.add(j)
            for pairs in pairings(cuts):
                orbit = {tuple(w)}
                for a, b in pairs:
                    orbit |= {x[:a]+tuple(c ^ 1 for c in x[a:b])+x[b:] for x in orbit}
                subset = {index.get(canonical(x)) for x in orbit}
                subset.discard(None)  # Restoring the deleted edge must be legal.
                if subset.isdisjoint(dead):
                    col = sum(1 << i for i in subset)
                    add_row(col, columns)
                    supports.add(col)
        if n == 5:
            # Equal incidence in every surviving orbit gives equality over Z.
            for i in coordinates:
                for j in coordinates:
                    if all((c >> i ^ c >> j) & 1 == 0 for c in supports):
                        merged = equal[i] | equal[j]
                        for h in merged:
                            equal[h] = merged
        for z in orthogonal(columns, coordinates):
            add_row(z, eqs)
    if n == 5:
        live = set(range(len(legal)))-dead
        assert all(equal[i] == live for i in live)

    # Map the solution space back to the old rim by summing on the new letter.
    patterns = sorted(set(old[i] for i in range(len(legal)) if i not in dead))
    ids = {w: i for i, w in enumerate(patterns)}
    m = len(patterns)
    projected = {}
    for z in orthogonal(eqs, range(len(legal))):
        y = 0
        for i in bits(z):
            y ^= 1 << ids[old[i]]
        add_row(y, projected)
    constraints = list(orthogonal(projected, range(m)))
    combined = {}
    for i in range(n):
        for direction in (1, -1):
            order = [ids[canonical((x[i:]+x[:i])[::direction])] for x in patterns]
            assert len(set(order)) == m
            for z in constraints:
                add_row(sum(1 << order[j] for j in bits(z)), combined)
    for i in range(-1, n):
        event = sum(1 << j for j, x in enumerate(patterns) if i < 0 or x.count(x[i]) == 1)
        assert not reduce_vector(event, combined)
    signature = len(legal), len(dead), len(eqs), m, len(projected), m-len(combined)
    print("rim", n, signature, flush=True)
    assert signature == {
        5: (20, 10, 19, 5, 0, 0), 6: (61, 21, 55, 20, 2, 0),
        7: (182, 42, 157, 70, 10, 0), 8: (547, 85, 458, 231, 41, 6),
        9: (1640, 170, 1350, 735, 134, 48), 10: (4921, 341, 4025, 2290, 412, 242)
    }[n]


def check_tubes():
    gs = gcd(*(x for row in matrices() for x in row))
    assert gs == 30720 == 15*2**11
    six, si = states(6)
    wheel = [[4-len(set(w))] for w in six]
    assert wheel[:5] == [[2], [1], [0], [0], [1]]
    s = apply(strip(six, si, lambda x: [(x[i-1], x[i]) for i in range(6)]), BASIS)
    assert s == multiply(BASIS, s[:5])
    assert s[:5] == [[2, 0, 0, 0, 0], [0, 2, 0, 0, 0], [0, 0, 2, 0, 0],
                     [-1, 0, -3, 2, 6], [0, -6, -2, 8, 6]]
    orbit = Counter(si[w] for w in words(6, 4))
    cap = [row[0]*orbit[i] for i, row in enumerate(wheel)]
    assert cap[0] == 2  # Two unused colours and 12 labellings, normalized by 24.
    cap[0] //= 2
    assert multiply([cap], BASIS) == [[0, 6, -3, 2, 6]]
    t = [[1, 3, -1], [4, 3, -3], [0, 0, 1]]
    square = multiply(t, t)
    assert [[v % 4 for v in row] for row in multiply(square, square)] == [
        [1, 0, 2], [0, 1, 0], [0, 0, 1]]
    print("word gcd", gs, "hexagon and cap transfers checked", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for n in range(5, 11):
        check_rim(n)
    check_tubes()
