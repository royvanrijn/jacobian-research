"""Contraction counts along alternating strings. CPython 3.12, standard library."""
from collections import Counter
from fractions import Fraction
from heapq import heappop, heappush

from check_kempe_adjacent import index
from check_kempe_charge import disk, failures
from check_kempe_ring_controls import can_fill, matchings, normalized, ring_words
from check_kempe_seven import grow, wheel


def supports(w, t, live):
    # As in signatures, skip a pairing as soon as any output is dead.
    changes = tuple(i for i in range(len(w)) if w[i-1] ^ w[i] != t)
    for pairs in matchings(changes):
        orbit = {w}
        out = {(w, t)}
        for a, b in pairs:
            extra = set()
            for v in orbit:
                u = v[:a] + tuple(k ^ t for k in v[a:b]) + v[b:]
                q = index(u, t)
                if q[0] not in live or q < (w, t):
                    break
                extra.add(u)
                out.add(q)
            else:
                orbit |= extra
                continue
            break
        else:
            yield frozenset(out)


def projection(words, groups):
    # Rows for F(w)=sum z(S), with inverted lists for sparse elimination.
    ids = {w: i for i, w in enumerate(words)}
    rows = {}
    occurrences = [set() for _ in words]
    for i, ((w, _), cols) in enumerate(groups.items()):
        row = {ids[w]: -1}
        for col in cols:
            if col not in ids:
                ids[col] = len(occurrences)
                occurrences.append(set())
            row[ids[col]] = 1
        for k in row:
            occurrences[k].add(i)
        rows[i] = row

    n = len(words)
    heap, pivots = [], []

    def queue(k):
        if occurrences[k]:
            heappush(heap, (k < n, len(occurrences[k]), k))

    for k in range(len(occurrences)):
        queue(k)
    # Eliminate every support variable before any word. Among eligible
    # variables pivot first on one occurring in fewest remaining rows.
    while heap:
        _, count, k = heappop(heap)
        if count != len(occurrences[k]):
            continue
        i = min(occurrences[k], key=lambda j: len(rows[j]))
        row = rows.pop(i)
        scale = row.pop(k)
        if scale == -1:
            row = {y: -v for y, v in row.items()}
        elif scale != 1:
            row = {y: Fraction(v, scale) for y, v in row.items()}
        pivots.append((k, row))
        for y in row:
            occurrences[y].remove(i)
        occurrences[k].remove(i)
        for j in occurrences[k]:
            other = rows[j]
            factor = other.pop(k)
            for y, v in row.items():
                a = other.get(y, 0) - factor*v
                if a:
                    other[y] = a
                    occurrences[y].add(j)
                else:
                    del other[y]
                    occurrences[y].remove(j)
        occurrences[k].clear()
        for y in row:
            queue(y)
    assert not any(rows.values())
    free = set(range(n)) - {k for k, row in pivots}
    word_pivots = [(k, row) for k, row in pivots if k < n]
    assert all(y < n for k, row in word_pivots for y in row)
    basis = []
    for f in sorted(free):
        values = [0]*n
        values[f] = 1
        for k, row in reversed(word_pivots):
            values[k] = -sum(v*values[y] for y, v in row.items())
        basis.append(dict(zip(words, values, strict=True)))
    return (len(groups), len(ids), len(pivots)), basis


def vectors(n, adj, exclude=None):
    live = {w for w in ring_words(n) if not can_fill(w, adj)
            and (exclude is None or not exclude(w))}
    # A translated, normalized index gives the same support for the
    # same pairing. Generate only at the least index, then register at all.
    # For 0101... the permutation of the two unused colours exchanges
    # directions 2 and 3. Only the canonical indices 1 and 2 occur.
    def directions(w):
        return (1, 2, 3) if max(w) >= 2 else (1, 2)
    groups = {(w, h): set() for w in sorted(live) for h in directions(w)}
    for w, h in groups:
        for col in supports(w, h, live):
            for key in col:
                groups[key].add(col)
    while live:
        drop = {w for (w, h), cols in groups.items() if not cols}
        if not drop:
            break
        for w in drop:
            for h in directions(w):
                for col in groups.pop((w, h)):
                    for key in col:
                        if key in groups:
                            groups[key].discard(col)
        live -= drop
    assert live and all(max(w) >= 2 for w in live)
    assert len(groups) == 3*len(live)
    size, rows = projection(sorted(live), groups)
    print(n, len(live), size, len(rows), flush=True)
    return live, rows


def partial(adj, word, fill, rim):
    """Fill just the indicated deleted vertices. Return the resulting rim words."""
    labels = list(word) + [4]*(len(adj)-len(word))
    def visit(i):
        if i == len(fill):
            yield normalized(tuple(labels[j] for j in rim))
            return
        j = fill[i]
        for c in set(range(4)) - {labels[k] for k in adj[j]}:
            labels[j] = c
            yield from visit(i+1)
            labels[j] = 4
    yield from visit(0)


def digits(s):
    return tuple(map(int, s))


def singleton():
    # w=10. Its link is u,b,c,v,h. The tips on hu,hv are x=0,z=8.
    n, adj, link = disk((6, 6, 6, 6, 7))
    assert n == 10 and link == [11, 12, 13, 14, 9]
    live, rows = vectors(n, adj)
    assert len(live) == 1804 and len(rows) == 18
    weights, left = {}, {}
    for w in live:
        weights[w] = Counter(failures(adj, w))
        left[w] = Counter(partial(adj, w, [13, 14], [9, 0, 1, 2, 3, 4, 13, 14]))
    for row in rows:
        def count(store, key):
            return sum(row[w]*store[w][key] for w in live)
        e = count(weights, (10, 9))
        p, q = count(weights, (11, 0)), count(weights, (14, 8))
        a = count(weights, (11, 9))
        terms = ['0102123021', '0120121201', '0120210212', '0120230312',
                 '0121201202', '0123031313', '0123012013', '0123201303',
                 '0120132013', '0120132103']
        factors = [1280, 480, 684, 1284, 672, 816, 1488, 4416, 1224, 408]
        assert (41*(4*q+p-5*e) + 2274*count(left, digits('01230303'))
                - 15*(2*a+p-4*e)
                == sum(k*row[digits(w)] for w, k in zip(terms, factors, strict=True)))


def other_singletons():
    for link in ['65567', '65667', 'shared']:
        if link == 'shared':
            n, adj = grow(wheel([7, 5, 6, 6, 6]), 3, [6])
            assert n == 11 and adj[17] == {2, 3, 4, 5, 11, 12}
            x, h, v, z = 12, 5, 17, 4
        else:
            n, adj, rim = disk(digits(link))
            x, h, v, z = n, rim[-1], rim[-2], n-2
        live, rows = vectors(n, adj)
        assert (len(live), len(rows)) == {
            '65567': (112, 1), '65667': (484, 3), 'shared': (3824, 2)
        }[link]
        totals = [Counter() for row in rows]
        for word in live:
            for edge in failures(adj, word):
                for counter, row in zip(totals, rows, strict=True):
                    counter[edge] += row[word]
        for counter, row in zip(totals, rows, strict=True):
            def weight(i, j):
                return counter[max(i, j), min(i, j)]
            s = weight(x, h)
            t = weight(h, v)
            q = weight(v, z)
            assert 4*q == 2*t+s
            if link == 'shared':
                assert t == 5*s+48*row[digits('01010202013')]
            elif link == '65567':
                assert q == s
            else:
                p = weight(rim[0], 0)
                assert q == s+6*row[digits('012010103')]
                assert 4*q+p-5*s == 48*row[digits('012323203')]


def transmit(link, expected):
    # x is before u and w after u on the link of h. The six b is
    # the outer tip of uw. First remove the patch ending at x,u.
    target = digits('01230303')
    if link in ('shared5', 'shared6'):
        # The sending seven is in the wheel at its private five.
        m, adj = grow(wheel([7, 5, int(link[-1]), 6, 6]), 3, [6])
        assert adj[m+6] == {2, 3, 4, 5, m, m+1}
        n, adj = grow((m, adj), 3, [6, 5])
        x, u, h = n+1, n+6, 7
        rim = [h, x, n, 2, 3, 4, 5, 6]
    else:
        m, adj, _ = disk(digits(link))
        n, adj = grow((m, adj), m-3, [6, 5])
        x, u, h = n, len(adj)-3, n-1
        rim = [h, x, u-1, n-6, n-5, n-4, n-3, n-2]
    b, w = u+1, u+2
    assert adj[u] == {h, x, rim[2], rim[3], b, w}
    assert adj[b] == {*rim[3:7], u, w}
    assert adj[w] == {*rim[6:8], h, u, b}

    def excluded(word):
        # The incoming eight-rim at x is already known to miss target.
        assert n == 12 and u == n+4
        return target in partial(adj, word, [u-1, u, b, w],
                                 [h, 0, 1, 2, 3, 4, u-1, u])

    live, rows = vectors(n, adj, excluded if link == '66667' else None)
    hits = 0
    totals = [Counter() for row in rows]
    for word in live:
        if target in partial(adj, word, range(n, u), rim):
            assert all(not row[word] for row in rows)
            hits += 1
        if any(row[word] for row in rows):
            for edge in failures(adj, word):
                for counter, row in zip(totals, rows, strict=True):
                    counter[edge] += row[word]
    for counter in totals:
        assert 4*counter[w, h] == 2*counter[u, h]+counter[u, x]
    result = len(live), len(rows), hits
    print(link, result, flush=True)
    assert result == expected


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    other_singletons()
    singleton()
    transmit('55667', (1105, 2, 6))
    transmit('56667', (4138, 4, 14))
    transmit('shared5', (9736, 2, 42))
    transmit('65667', (4329, 6, 15))
    transmit('66667', (15014, 23, 34))
    transmit('shared6', (35048, 4, 99))
