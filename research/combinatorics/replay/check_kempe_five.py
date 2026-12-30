"""Small boundary proofs in KEMPE_FIVE.md. Standard library, assertions enabled."""
from collections import Counter
from functools import cache
from itertools import combinations, product

PALETTE = range(4)
HEX = range(6)


def high(word):
    return tuple(c >> 1 for c in word)


def differences(a, b):
    return tuple(i ^ j for i, j in zip(a, b, strict=True))


def normal(word):
    """Quotient by palette permutations preserving the high partition."""
    w = tuple(c ^ word[0] for c in word)
    if next((c for c in w if c > 1), 2) == 3:
        return tuple(c ^ (c >> 1) for c in w)
    return w


def proper(word):
    return all(c != word[i - 1] for i, c in enumerate(word))


def names(row):
    seen = {}
    return tuple(seen.setdefault(x, len(seen)) for x in row)


def merge(d, blocks, edges):
    """Add equal-d edges, starting with connected blocks on a prefix."""
    p = list(blocks) + list(range(len(blocks), len(d)))
    for i, j in edges:
        if d[i] == d[j] and p[i] != p[j]:
            a, b = p[i], p[j]
            p = [a if u == b else u for u in p]
    return names(p)


def pairings(points):
    if not points:
        yield ()
    for i in range(1, len(points), 2):
        for left in pairings(points[1:i]):
            for right in pairings(points[i + 1:]):
                yield ((points[0], points[i]),) + left + right


@cache
def arcs(bit):
    # Point i lies on edge (i-1,i).
    return tuple(pairings(tuple(i for i, a in enumerate(bit) if a != bit[i - 1])))


def regions(n, pairs):
    return names(tuple(i <= k < j for i, j in pairs) for k in range(n))


@cache
def switches(word, h):
    """For each pairing return every possible subset flip and its regions."""
    # The unchanged functional vanishes exactly on {0,h}.
    functional = {1: 2, 2: 1, 3: 3}[h]
    fixed = tuple((c & functional).bit_count() % 2 for c in word)
    result = []
    for matching in arcs(fixed):
        choices = []
        for flags in product((False, True), repeat=len(matching)):
            pairs = tuple(e for e, take in zip(matching, flags) if take)
            updated = tuple(c ^ (h if sum(i <= k < j for i, j in pairs) % 2 else 0)
                            for k, c in enumerate(word))
            choices.append((updated, regions(len(word), pairs)))
        result.append(tuple(choices))
    return tuple(result)


def test_exterior(word, accepts, last_switch):
    """Return all initial pairings for which the sufficient test fails."""
    def last(w, p):
        if accepts(w, p):
            return True
        return last_switch and all(any(accepts(u, p) for u, _ in options)
                                   for options in switches(w, 1))

    def middle(w):
        return any(all(any(last(u, p) for u, p in options)
                       for options in switches(w, h)) for h in (2, 3))

    return [options[-1][1] for options in switches(word, 1)
            if not any(middle(w) for w, _ in options)]


# The neighbours of the centre have colours 0,3,0,2,1. The centre has bit 1.
RIM = (0, 3, 0, 2, 1)


@cache
def annulus(s):
    edges = []
    t = 0
    for i, length in enumerate(s):
        edges.extend((i, j % sum(s)) for j in range(t, t + length + 1))
        t += length
    return tuple(edges)


def outside_words(s):
    available = [set(PALETTE) for _ in range(sum(s))]
    for i, j in annulus(s):
        available[j].discard(RIM[i])
    return filter(proper, product(*available))


@cache
def fills(s, bit, word):
    available = [set(PALETTE) for _ in RIM]
    for i, j in annulus(s):
        available[i].discard(word[j])
    result = set()
    for rim in product(*available):
        if not proper(rim):
            continue
        for centre in set(PALETTE) - set(rim):
            z = high(rim + (centre,))
            if any(a == 1 and z[i] != z[5] for i, a in enumerate(bit)):
                result.add(z)
    return result


def star_test(s, word, old_rim):
    n = len(word)
    x = high(old_rim) + (1,)
    edges = ([(n + i, j) for i, j in annulus(s)] +
             [(n + i, n + (i + 1) % 5) for i in range(5)] +
             [(n + i, n + 5) for i in range(5)])

    @cache
    def accepts(w, partition):
        delta = differences(high(word), high(w))
        for z in fills(s, x[:5], w):
            d = delta + differences(x, z)
            if len(set(merge(d, partition, edges))) == 2:
                return True
        return False

    return test_exterior(word, accepts, True)


def digits(row):
    return ''.join(map(str, row))


def check_diamond():
    # Boundary t1 t2 t3 t4 D0 A0. Interior B A1 C v.
    edges = [(6, 5), (8, 4), (6, 7), (7, 8)]
    edges += [(i + 6, j) for i in range(3) for j in (i, i + 1)]
    edges += [(9, j) for j in range(4, 9)]
    old_inside = (3, 0, 2, 3)

    def valid(w):
        return all(w[i] != w[j] for i, j in edges if j != 9 and i != 9)

    @cache
    def targets(w):
        return {high(w + t) for t in product(PALETTE, repeat=4)
                if valid(w + t) and all(t[-1] != c for c in w[4:] + t[:3])
                and any(t[i] >> 1 != t[-1] >> 1 for i in (0, 2))}

    counts = Counter()
    for prefix in product(PALETTE, repeat=4):
        word = prefix + (1, 0)
        if not proper(word) or not valid(word + old_inside):
            continue
        x = high(word + old_inside)

        def accepts(w, p):
            return any(len(set(merge(differences(x, z), p, edges))) == 2
                       for z in targets(w))

        assert not test_exterior(word, accepts, True)
        counts[bool(test_exterior(word, accepts, False))] += 1
    assert counts == {False: 2, True: 2}
    print('Diamond, passing before and after the last switch', counts[False], counts[True])


def check_stars():
    results = Counter()
    residual = []
    for s in product((1, 2, 3), repeat=5):
        if sum(s) > 7:
            continue
        shape = min(t[i:] + t[:i] for t in (s, s[::-1]) for i in range(5))
        for word in outside_words(s):
            # Put the bit being tested in the high position.
            swap = lambda w: tuple((c >> 1) + 2 * (c & 1) for c in w)
            low = star_test(s, swap(word), swap(RIM))
            high_bad = star_test(s, word, RIM)
            results[digits(shape), bool(low) + bool(high_bad)] += 1
            if low and high_bad:
                assert len(low) == len(high_bad) == 1
                residual.append(tuple(map(digits, (s, word, low[0], high_bad[0]))))
    for shape in sorted({k for k, _ in results}):
        print(shape, [results[shape, j] for j in (0, 1, 2)])
    assert sum(results.values()) == 338
    assert residual == [
        ('11122', '3213132', '0122221', '0012100'),
        ('12211', '2121313', '0102222', '0102030'),
        ('13111', '2101213', '0123211', '0111020'),
        ('13111', '2120213', '0122211', '0121030'),
        ('22111', '2321213', '0121311', '0001210'),
    ]
    assert all(not results[shape, i] for shape in ('11111', '11112', '11212')
               for i in (1, 2))
    print('Remaining words', residual)


# Work outward from the centre. A state of the disk still unexposed
# gives the new boundary colours and the partition by difference paths.
WORDS = sorted({normal(w) for w in product(PALETTE, repeat=6) if proper(w)})
PENTAGON = (0, 2, 3, 4, 5)
CLOSE = [(0, 2)] + [(6, i) for i in PENTAGON]


@cache
def states(x):
    return tuple((w, regions(6, p)) for w in WORDS
                 for p in arcs(differences(x, high(w))))


def replace(w, i, a):
    return w[:i] + (a,) + w[i + 1:]


def replacements(w, i):
    return set(PALETTE) - {w[i - 1], w[i], w[(i + 1) % 6]}


def initial(x):
    same = [i for i in PENTAGON if x[i]]
    for w, p in states(x):
        if w[0] == w[2]:
            continue
        d = differences(x, high(w))
        for c in set(PALETTE) - {w[i] for i in PENTAGON}:
            if all(w[i] >> 1 != c >> 1 for i in same):
                if len(set(merge(d + (1 ^ (c >> 1),), p, CLOSE))) == 2:
                    yield w, p
                    break


@cache
def transitions(x, inside, i):
    # From the unexposed disk after the move, glue the two triangles
    # back. Vertex i becomes internal and its replacement gets index 6.
    edges = [(6, i), (6, (i - 1) % 6), (6, (i + 1) % 6)]
    result = []
    for w, p in states(x):
        for c in replacements(w, i):
            d = differences(x + (inside,), high(w + (c,)))
            groups = merge(d, p, edges)
            if groups.count(groups[i]) == 1:  # an entire component disappears
                continue
            before = (normal(replace(w, i, c)), names(replace(groups[:6], i, groups[6])))
            result.append(((w, p), before))
    return result


@cache
def last_disks(word):
    # Two interior vertices meeting opposite triples of edges.
    result = []
    for j in range(3):
        rim = tuple((i + j) % 6 for i in HEX)
        left = rim[:4]
        right = rim[3:] + rim[:1]
        edges = [(i, (i + 1) % 6) for i in HEX] + [(6, 7)]
        edges += [(6, i) for i in left] + [(7, i) for i in right]

        def extend(w):
            for a in set(PALETTE) - {w[i] for i in left}:
                for b in set(PALETTE) - {a} - {w[i] for i in right}:
                    yield high(w + (a, b))

        for x in set(extend(word)):
            options = set()
            for w in WORDS:
                for z in extend(w):
                    p = merge(differences(x, z), (), edges)
                    if set(p) == set(p[:6]):
                        options.add((w, p[:6]))
            result.append(options)
    return result


def check_sweep():
    visits, remaining = Counter(), Counter()

    def visit(old, degrees, allowed, depth):
        visits[depth] += 1
        if not test_exterior(old, lambda w, p: (normal(w), p) in allowed, False):
            return
        remaining[depth] += 1
        assert depth < 9
        assert all(options & allowed for options in last_disks(old))
        for i in HEX:
            if degrees[i] < 4:
                continue
            new_deg = tuple(3 if j == i else a + int((j - i) % 6 in (1, 5))
                            for j, a in enumerate(degrees))
            for c in replacements(old, i):
                new = replace(old, i, c)
                table = transitions(high(new), old[i] >> 1, i)
                valid = {s for s, previous in table if previous in allowed}
                visit(normal(new), new_deg, valid, depth + 1)

    for w in WORDS:
        if w[0] == w[2] or len({w[i] for i in PENTAGON}) != 4:
            continue
        x = high(w)
        if sum(x[i] for i in PENTAGON) == 3:
            x = tuple(1 - a for a in x)
        same = [i for i in PENTAGON if x[i]]
        if len(same) == 2 and not any(x[PENTAGON[i - 1]] and x[j]
                                      for i, j in enumerate(PENTAGON)):
            visit(w, (4, 2, 4, 3, 3, 3), set(initial(x)), 0)
    assert [visits[i] for i in range(10)] == [20, 56, 112, 328, 960, 2416, 4256, 3872, 5632, 5632]
    print('Visited', [visits[i] for i in range(10)])
    counts = [remaining[i] for i in range(10)]
    print('Requiring another move or closure', counts)
    assert counts == [20, 40, 80, 192, 496, 992, 800, 1024, 1024, 0]


def verify_surface(faces):
    """Recognize a triangulated sphere, then rule out short separations."""
    vertices = set().union(*faces)
    assert vertices == set(range(len(vertices)))
    adj = [{j for f in faces if i in f for j in f if j != i} for i in vertices]
    assert sum(map(len, adj)) == 6 * len(adj) - 12 and min(map(len, adj)) >= 5
    assert len({frozenset(f) for f in faces}) == len(faces) == 2 * len(adj) - 4
    incidence = Counter(e for f in faces for e in combinations(sorted(f), 2))
    assert set(incidence.values()) == {2}

    def connected(s):
        seen = {min(s)}
        while True:
            new = seen | (set().union(*(adj[i] for i in seen)) & s)
            if new == seen:
                return s == seen
            seen = new

    assert connected(vertices) and all(connected(row) for row in adj)
    for i, row in enumerate(adj):
        for j in row:
            assert len(row & adj[j]) == 2  # no extra triangle

    def induced(path):
        for j in adj[path[-1]] - set(path):
            if j < path[0]:
                continue
            hits = adj[j] & set(path)
            if len(path) >= 2 and path[0] in hits:
                if hits == {path[0], path[-1]} and len(path) >= 3:
                    assert len(path) == 4
                    assert set.intersection(*(adj[i] for i in path + [j]))
            elif len(path) < 4 and len(hits) == 1:
                induced(path + [j])

    for i in vertices:
        induced([i])
    return adj


def tube(k):
    faces = [(0, 1, 2)] + [(6, i, PENTAGON[t - 1]) for t, i in enumerate(PENTAGON)]
    rim = list(HEX)
    for layer in range(k):
        for j, i in enumerate((0, 5, 4, 3, 2, 1)):
            a = 7 + 6 * layer + j
            faces += [(a, rim[i], rim[t]) for t in (i - 1, (i + 1) % 6)]
            rim[i] = a
    a = 7 + 6 * k
    b = a + 1
    r = rim[1:] + rim[:1]
    faces += [(a if i < 3 else b, r[i], r[(i + 1) % 6]) for i in HEX]
    return faces + [(a, b, r[0]), (a, b, r[3])]


def check_pair(rows, centre, x, y, common):
    rings = [[ord(c) - 97 for c in r] for r in rows.split(',')]
    faces = {tuple(sorted((i, j, r[t - 1]))) for i, r in enumerate(rings)
             for t, j in enumerate(r)}
    adj = verify_surface(faces)
    assert adj == list(map(set, rings))
    n = len(rings)
    vertices = set(range(n))
    rim = sum(1 << v for v in adj[centre])
    assert rim.bit_count() == 5
    assert len({(x >> i & 1, y >> i & 1) for i in adj[centre]}) == 4
    edges = [(i, j) for i in vertices for j in adj[i] if i < j]

    def parts(bits):
        return merge([(bits >> i) & 1 for i in range(n)], (), edges)

    assert [(i, j) for i, j in edges if all((t >> i ^ t >> j) & 1 == 0
            for t in (x, y))] == [(centre, common)]
    for bit in (x, y):
        assert bit >> centre & 1 and (bit & rim).bit_count() == 2
        a, b = [v for v in adj[centre] if bit >> v & 1]
        assert a not in adj[b]
        d = [(bit >> i) & 1 for i in range(n)]
        p = merge(d, (), [(i, j) for i, j in edges if centre not in (i, j)])
        assert len({p[i] for i in adj[centre] if d[i]}) == 1

    def targets(w):
        if len(w) < n:
            i = max(vertices - w.keys(), key=lambda t: len(adj[t] & w.keys()))
            for c in set(PALETTE) - {w[j] for j in adj[i] if j in w}:
                yield from targets({**w, i: c})
        else:
            yield [sum(1 << i for i in vertices if w[i] in (3, c)) for c in range(3)]

    tally = Counter()
    single = {x: set(), y: set()}
    for cuts in targets({centre: 3, rings[centre][0]: 0, rings[centre][1]: 1}):
        for t in (x, y):
            single[t].update(z for z in cuts if not z & t & rim and len(set(parts(t ^ z))) == 2)
        for z, w in product(cuts, repeat=2):
            if not z & x & rim and not w & y & rim:
                tally[z == w, len(set(parts(x ^ z))), len(set(parts(y ^ w)))] += 1
    successes = [tally[same, 2, 2] for same in (False, True)]
    counts = [len(single[t]) for t in (x, y)]
    assert (successes, counts) == {14: ([6, 0], [10, 10]), 17: ([0, 8], [12, 12])}[n]
    print(n, 'vertices, success counts (different, same)', successes, 'cuts', counts)


def check_subdivision():
    # Number each midpoint at the first encounter of its edge.
    mid = {}

    def edge(a, b):
        return mid.setdefault(tuple(sorted((a, b))), 12 + len(mid))

    faces = []
    for i in range(5):
        j = (i + 1) % 5
        for a, b, c in ((10, i, j), (11, i+5, j+5), (i, j, i+5), (j, i+5, j+5)):
            u, v, w = edge(a, b), edge(b, c), edge(c, a)
            faces.extend([(a, u, w), (b, u, v), (c, v, w), (u, v, w)])
    adj = verify_surface(faces)
    assert [len(r) for r in adj] == [5]*12 + [6]*30 and all(min(r) >= 12 for r in adj[:12])
    rim = [edge(10, i) for i in range(5)]
    ring = [j for i in range(5) for j in (edge(i, (i-1) % 5), i)]
    s = (2,)*5
    assert all(ring[j] in adj[rim[i]] for i, j in annulus(s))
    old = tuple(map(int, '323003023231013012023103020121232310313210'))
    new = tuple(map(int, '103322210332021301103203002123101012030312'))
    assert tuple(old[i] for i in rim) == RIM and old[10] == 3
    assert digits(old[i] for i in ring) == '2312131030'
    assert all(ring[j - 1] in adj[i] for j, i in enumerate(ring))
    edges = [(i, j) for i, row in enumerate(adj) for j in row if i < j]
    disk = [(i, j) for i, j in edges if 10 not in (i, j)]
    exterior = [(i, j) for i, j in disk if i not in rim and j not in rim]
    assert all(old[i] != old[j] for i, j in disk)
    assert all(new[i] != new[j] for i, j in edges)
    z = tuple(c.bit_count() % 2 for c in new)
    for k in (1, 2):
        w = tuple((c >> 1) + 2*(c & 1) for c in old) if k == 1 else old
        x = high(w)
        a, b = [i for i in rim if x[i]]
        p = merge(x, (), disk)
        assert p[a] == p[b]
        p = merge(x, (), exterior)
        partition = names(p[i] for i in ring)
        bad = star_test(s, tuple(w[i] for i in ring), tuple(w[i] for i in rim))
        assert digits(partition) == ('0110222320', '0010203304')[k - 1]
        assert partition in bad
        d = differences(x, z)
        assert d[a] == d[b] != d[10] and len(set(merge(d, (), edges))) == 2
        print('42 vertices, bit', k, 'unresolved exterior', digits(partition), 'repaired')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    check_stars()
    check_diamond()
    check_sweep()
    for layers in range(1, 6):
        verify_surface(tube(layers))
    check_pair('bcdef,afghc,abhid,acije,adjkf,aeklgb,bflmh,bgmic,chmnjd,'
               'dinke,ejnlf,fknmg,glnih,imlkj', 0, 8933, 5801, 5)
    check_pair('bcdef,afghc,abhid,acijke,adklf,aelmgb,bfmnh,bgnoic,chojd,'
               'diopk,djpqle,ekqmf,flqng,gmqpoh,hnpji,jonqk,kpnml', 9, 87717, 92718, 14)
    check_subdivision()
