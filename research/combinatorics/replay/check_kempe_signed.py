"""Parity in two adjacent deletions. CPython 3.12, standard library, run without -O."""
from itertools import product

from check_kempe_adjacent import index, matchings, projected_basis, survivors


def word(s):
    return tuple(map(int, s))


def parity(w, t):
    if t == 0:
        return 0
    changes = sum(c ^ w[i-1] != t for i, c in enumerate(w))
    assert changes % 2 == 0
    return (len(w) + changes//2) % 2


def transport(w, v, h):
    # First flip the components outside {0,h}, then those inside.
    t = 2 if h == 1 else 1
    x = tuple(a if a in (0, h) else b for a, b in zip(w, v, strict=True))
    return parity(x, t) ^ parity(v, t) ^ parity(v, v[0])


def options(w, h, allowed):
    changes = tuple(i for i in range(len(w)) if w[i-1] ^ w[i] != h)
    for pairs in matchings(changes):
        orbit = {w}
        for a, b in pairs:
            orbit |= {v[:a] + tuple(c ^ h for c in v[a:b]) + v[b:] for v in orbit}
        moves = {(index(v, h), transport(w, v, h)) for v in orbit}
        if all(u in allowed for (u, k), s in moves):
            assert len(dict(moves)) == len(moves)
            t = len({tuple(a <= j < b for a, b in pairs)
                     for j, c in enumerate(w) if c in (0, h)})
            yield pairs, t, tuple(sorted(moves))


def columns(live):
    data = {(w, h): tuple(options(w, h, live)) for w in live for h in (1, 2, 3)}
    pools = {}
    for (w, h), choices in data.items():
        for pairs, t, orbit in choices:
            off = orbit[0][1]
            dist = tuple((u, r ^ off) for u, r in orbit)
            sources = pools.setdefault((pairs, dist), set())
            assert (w, h) not in sources and ((w, h), 0) in orbit
            sources.add((w, h))
    for (pairs, dist), sources in pools.items():
        assert sources == set(dict(dist))
    return data


def binary(live, data):
    ids = {key: i for i, key in enumerate(product(live, (0, 1)))}
    pivots = {}

    def reduce_row(row):
        while row:
            p = row.bit_length() - 1
            if p not in pivots:
                break
            row ^= pivots[p]
        return row

    def push(row):
        rem = reduce_row(row)
        if rem:
            pivots[rem.bit_length() - 1] = rem

    for w in live:
        for s in (0, 1):
            bit = 1 << ids[w, s]
            incidence = bit if s else 0
            for h in (1, 2, 3):
                row = bit
                for pairs, t, orbit in data[w, h]:
                    tag = pairs, tuple((u, r ^ s) for u, r in orbit)
                    x = 1 << ids.setdefault(tag, len(ids))
                    row ^= x
                    if t % 2:
                        incidence ^= x
                push(row)
            push(incidence)
    for w in live:
        assert reduce_row((1 << ids[w, 0]) ^ (1 << ids[w, 1])) == 0
    if len(live[0]) == 7:
        for w in [word(s) for s in ('0101023', '0102012', '0102021')]:
            for s in (0, 1):
                assert reduce_row(1 << ids[w, s]) == 0
    return len(ids), len(pivots)


def small(counts):
    # Trim the possible data of a single state at words of multiplicity two.
    live = [w for w in counts if counts[w]]
    data = columns(live)
    states = {}
    for w in live:
        if counts[w] != 2:
            continue
        entries = states[w] = set()
        for triple in product(*(data[w, h] for h in (1, 2, 3))):
            for interior in range(4):
                bit = (sum(t for pairs, t, orbit in triple) + (interior != 0)) % 2
                entries.add((bit, interior, triple))

    def ok(bit, interior, triple):
        for h, (pairs, t, orbit) in enumerate(triple, 1):
            for (u, k), delta in orbit:
                if counts[u] == 2 and not any(
                        r == bit ^ delta and (j == k) == (interior == h)
                        and other[k-1][0] == pairs for r, j, other in states[u]):
                    return False
        return True

    while True:
        new = {w: {s for s in entries if ok(*s)} for w, entries in states.items()}
        if not all(new.values()):
            return 'empty'
        if new == states:
            break
        states = new
    # Each forced (direction, pairing) gives two interior incidences.
    for goal in live:
        if counts[goal] != 4:
            continue
        forced = set()
        for entries in states.values():
            for h in (1, 2, 3):
                if any(j != h for r, j, triple in entries):
                    continue
                choices = {triple[h-1] for r, j, triple in entries}
                if len(choices) == 1:
                    (pairs, t, orbit), = choices
                    forced.update((k, pairs) for (u, k), delta in orbit if u == goal)
        if len(forced) >= 5:
            return ''.join(map(str, goal))
    raise AssertionError("candidate survived")


def heptagon(live, groups, data):
    # A circuit reversing the sign.
    first = list(map(word, '0101023 0101203 0101213 0101231 0101232'.split()))
    for i, (w, v, h) in enumerate(zip(first, first[1:] + first[:1],
                                      (2, 1, 2, 3, 2), strict=True)):
        choices = data[w, h]
        assert choices
        assert len({k for _, _, orb in choices for (u, k), d in orb if u == v}) == 1
        for pairs, t, orb in choices:
            assert {d for (u, k), d in orb if u == v} == {int(i == 0)}

    size, basis = projected_basis(live, groups)
    assert size == (195, 205, 172) and len(basis) == 6

    def counts(a, b, c, d, z, f):
        coeff = a, b, c, d, c+d-z, f
        return {w: sum(t*r[w] for t, r in zip(coeff, basis, strict=True)) for w in live}

    for r in basis:
        a, b, c, d, z, f = [r[word(s)] for s in
                             '0101023 0102012 0102013 0102021 0102121 0121023'.split()]
        assert r == counts(a, b, c, d, z, f)
        assert all(r[w] == a for w in first)
        assert r[word('0102101')] == b-z
        assert sum(r.values()) == 16*(b+d) + 20*(c+f+d-b) - 5*a
        assert r[word('0123121')] == c+f-a
        assert r[word('0102103')] == c+d-b
        assert r[word('0121203')] == f+d-b
        assert r[word('0123132')] == c+f-a-2*b+2*d+z
        assert r[word('0123102')] == c+f-a-b+2*d-z

    # At most 103 members imply b+d <= 6 and c+f <= 14.
    out = {}
    for b in range(0, 7, 2):
        for d in range(0, 7-b, 2):
            if b+d == 0:
                continue
            for c in range(0, 15, 2):
                for f in range(0, 15-c, 2):
                    for a, z in product(range(0, c+f+1, 4), range(0, b+1, 2)):
                        n = 16*(b+d) + 20*(c+f+d-b) - 5*a
                        if n >= 104 or min(c+d-b, f+d-b) < 0:
                            continue
                        m = counts(a, b, c, d, z, f)
                        if min(m.values()) < 0:
                            continue
                        assert sum(m.values()) == n
                        out[a, b, c, d, z, f] = (n, small(m))
    assert out == {(0, 2, 0, 2, 0, 0): (64, 'empty'),
                   (0, 2, 0, 2, 2, 0): (64, 'empty'),
                   (0, 0, 0, 2, 0, 0): (72, '0123102'),
                   (0, 2, 2, 0, 0, 2): (72, '0123012'),
                   (0, 2, 2, 0, 2, 2): (72, '0123121')}
    for key, result in out.items():
        print(key, result)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for n, expected in [(6, (90, 90)), (7, (410, 408))]:
        live, groups = survivors(n)
        data = columns(live)
        assert binary(live, data) == expected
        print(n, 'variables and rank', expected)
        if n == 7:
            heptagon(live, groups, data)
