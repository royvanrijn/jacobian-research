"""Two adjacent deletions. CPython 3.12, standard library, run without -O."""
from fractions import Fraction
from itertools import combinations

import check_kempe_cuts as cuts
import check_kempe_span as span
from check_kempe_ring_controls import matchings, normalized, ring_words


def paths(word):
    return word[:4], word[3:] + word[:1]


def lists(word):
    return tuple(set(range(4)) - set(path) for path in paths(word))


def fills(word):
    left, right = lists(word)
    return any(a != b for a in left for b in right)


def index(word, t):
    # The new name of the first letter translated by t gives the
    # direction of t under the affine palette permutation.
    a = normalized(word + (word[0] ^ t,))
    return a[:-1], a[-1]


def signatures(word, t):
    changes = tuple(i for i in range(len(word)) if word[i-1] ^ word[i] != t)
    for pairs in matchings(changes):
        orbit = {word}
        for a, b in pairs:
            orbit |= {x[:a] + tuple(c ^ t for c in x[a:b]) + x[b:] for x in orbit}
        yield frozenset(index(x, t) for x in orbit)


def survivors(n):
    words = ring_words(n)
    live = {w for w in words if not fills(w)}
    assert (len(words), len(live)) == {6: (31, 18), 7: (91, 65)}[n]
    groups = {(w, t): set(signatures(w, t)) for w in sorted(live) for t in (1, 2, 3)}
    while True:
        groups = {i: {col for col in cols if all(u in live for u, t in col)}
                  for i, cols in groups.items() if i[0] in live}
        drop = {w for (w, t), cols in groups.items() if not cols}
        if not drop:
            break
        live -= drop
    for i, cols in groups.items():
        for col in cols:
            assert i in col and all(col in groups[j] for j in col)
    assert all(max(w) >= 2 for w in live)  # all surviving words fix the palette
    return sorted(live), groups


def projected_basis(live, groups):
    # F(w) is the sum of contributions of supports containing (w,t).
    # Pivot on supports first, leaving the equations on F alone.
    ids = {w: i for i, w in enumerate(live)}
    pivots = {}
    for (w, t), cols in groups.items():
        row = {ids[w]: Fraction(-1)}
        for col in cols:
            row[ids.setdefault(col, len(ids))] = Fraction(1)
        while row:
            p = max(row)
            a = row[p]
            if p not in pivots:
                pivots[p] = {k: v/a for k, v in row.items()}
                break
            for k, v in pivots[p].items():
                row[k] = row.get(k, 0) - a*v
                if not row[k]:
                    del row[k]
    basis = []
    for i in range(len(live)):
        if i not in pivots:
            vals = [Fraction(0)]*len(live)
            vals[i] = Fraction(1)
            for p in sorted(pivots):
                if p < len(live):
                    vals[p] = -sum(a*vals[k] for k, a in pivots[p].items() if k != p)
            basis.append(dict(zip(live, vals, strict=True)))
    return (len(groups), len(ids), len(pivots)), basis


def apex(word, side):
    colour, = lists(word)[side]
    rim = (colour,) + paths(word)[1-side]
    i, = [j for j in range(5) if rim[j-1] == rim[(j+1) % 5]]
    return i, rim[i] ^ rim[i-1]


def hexagon():
    live, groups = survivors(6)
    names = dict(zip(live, "ABCDEFGHIJKLXMYN", strict=True))
    words = {v: k for k, v in names.items()}
    size, (row,) = projected_basis(live, groups)
    assert size == (48, 45, 43)
    assert all(row[w] == (2 if names[w] in 'XY' else 1) for w in live)
    assert all(max(map(len, lists(w))) <= 1 for w in live)
    for i, lifts in enumerate(('ABCDEFGHIJ', 'ABEFGHKLMN')):
        assert {names[w] for w in live if lists(w)[i]} == set(lifts)
        assert [apex(words[name], i) for name in lifts] == [
            tuple(map(int, pair)) for pair in (
                '31 23 43 11 03 03 32 23 43 12',
                '21 21 03 03 33 33 41 11 41 11')[i].split()]

    def options(name, h):
        return {''.join(sorted(names[w] + str(t) for w, t in support))
                for support in groups[words[name], h]}
    for i, pairs in enumerate(('B1C B2E G3J', 'G2L K3L')):
        for a, h, b in pairs.split():
            t = int(h)
            assert options(a, t) == {a + h + b + h}
            ca, = lists(words[a])[i]
            cb, = lists(words[b])[i]
            assert ca ^ cb in (0, t)
            assert apex(words[a], i)[0] != apex(words[b], i)[0]
    assert options('E', 3) == {'E3F3', 'E3X3'}
    assert options('X', 1) == {'L1X1', 'M1X1'}
    assert options('X', 2) == {'C3X2', 'J2X2'}
    assert options('X', 3) == {'E3X3', 'X3Y3'}
    print('Hexagon', size, 'projection 1')
    for w in live:
        print(names[w], ''.join(map(str, w)), int(row[w]),
              *(apex(w, i) if lists(w)[i] else '-' for i in (0, 1)))


def heptagon():
    live, groups = survivors(7)
    size, basis = projected_basis(live, groups)
    assert len(live) == 65 and size == (195, 205, 172) and len(basis) == 6
    both = [w for w in live if all(lists(w))]
    assert len(both) == 14
    for row in basis:
        def value(s):
            return row[tuple(map(int, s))]
        b, d, u, z = map(value, ('0102012', '0102021', '0102101', '0102121'))
        assert u + z == b
        assert sum(row[w] for w in both) == 6*(b+d)
        assert sum(row[w]*len(lists(w)[1]) for w in live) == 10*(b+d)
    cols = sorted(tuple(row[w] for row in basis) for w in both)
    expected = []
    for s, m in [('0102012', 4), ('0102021', 6), ('0102101', 2), ('0102121', 2)]:
        expected += [tuple(row[tuple(map(int, s))] for row in basis)]*m
    assert cols == sorted(expected)
    print('Heptagon', size, 'projection 6, shared columns 4+6+2+2')


def valid(adj, state, missing):
    seen = 0
    for part in state:
        assert not part & seen
        assert all(not adj[i] & part for i in cuts.vertices(part))
        seen |= part
    assert seen == ((1 << len(adj))-1) ^ missing


def distance(adj, orbit, w):
    # Move the omitted vertex from 0 to w at every eligible class member.
    starts = set()
    for c in orbit:
        for i, part in enumerate(c):
            if part & adj[0] == 1 << w:
                child = list(c)
                child[i] ^= 1 | (1 << w)
                valid(adj, child, 1 << w)
                starts.add(cuts.canonical(child))
    assert len(starts)*5 == 3*len(orbit)
    seen = set(starts)
    layer = starts
    for d in range(4):
        for c in layer:
            for i, part in enumerate(c):
                if not part & adj[w]:
                    full = list(c)
                    full[i] |= 1 << w
                    valid(adj, full, 0)
                    return d
        if d == 3:
            break
        children = set()
        for c in layer:
            for i, j in combinations(range(4), 2):
                for comp in cuts.components(adj, c[i] | c[j]):
                    child = list(c)
                    child[i] ^= comp
                    child[j] ^= comp
                    children.add(cuts.canonical(child))
        layer = children - seen
        seen |= layer
    raise AssertionError('No witness within three switches')


def examples():
    for n in sorted(cuts.DATA) + [237, 307]:
        if n in cuts.DATA:
            adj, seed = span.fixture(n)
            orbit = cuts.kempe(adj, seed)
        else:
            adj, orbit, _ = span.modified_disk(n == 307)
        assert len(orbit) == (80 if n == 99 else 20)
        result = [distance(adj, orbit, w) for w in range(1, 6)]
        assert result == [2, 2, 3 if n in (81, 87, 99) else 2, 2, 2]
        print(n, len(orbit), result)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    hexagon()
    heptagon()
    examples()
