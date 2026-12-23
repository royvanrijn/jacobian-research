"""Finite part of the consecutive short cuts theorem. Python >= 3.10, no -O."""
from itertools import combinations, product

import check_kempe_cuts as examples


def admissible(w):
    return all((w[i] == 'c') == (w[i-1] == 'd') and
               not (w[i] == w[i-1] == 'b') and
               (w[i] == 'd') == (w[i-5] == 'd') for i in range(10))


def words():
    # c and d repeat after five positions. The other slots can be a or b.
    for left in product('abcd', repeat=5):
        for right in product(*['ab' if t in 'ab' else t for t in left]):
            w = ''.join(left + right)
            if admissible(w):
                yield w


def membership(w):
    return {i for i in range(5) if w[i] != w[i+5]}


def lines(w):
    # L[2j] = A_j and L[2j+1] = B_{j+1}, in vertex notation.
    return tuple(int(b) for j in range(10)
                 for b in (w[j] in 'bd', w[(j+1) % 10] in 'bc'))


def states(w):
    l = lines(w)
    return tuple((l[j-1], l[j]) for j in range(20))


RIM = [''.join('abacd'[(i-j) % 5] for j in range(10)) for i in range(5)]
CENTER = 'ab' * 5
CENTERS = {CENTER, CENTER[::-1]}
U = ['bdcdcadcdc', 'cadcdcbdcd', 'dcbdcdcadc', 'cdcadcdcbd', 'dcdcbdcdca']


def normalized(w):
    return tuple(a ^ b for a, b in zip(lines(w), lines(RIM[0])))


def row(w):
    l = normalized(w)
    return ''.join(map(str, [l[4], l[3], l[5], 1-l[7], l[6], l[8]]))


def complex_data():
    alphabet = set(words())
    assert len(alphabet) == 268 and set(RIM) <= alphabet
    profiles = {w: states(w) for w in alphabet}
    adj = {w: set() for w in alphabet}
    for v, w in combinations(sorted(alphabet), 2):
        if all(a != b for a, b in zip(profiles[v], profiles[w])):
            adj[v].add(w)
            adj[w].add(v)
    faces = [(u, v, w) for u in sorted(alphabet) for v in adj[u] if u < v
             for w in adj[u] & adj[v] if v < w]
    edges = sorted({e for f in faces for e in combinations(f, 2)})
    nbr = {}
    for u, v in edges:
        nbr.setdefault(u, set()).add(v)
        nbr.setdefault(v, set()).add(u)
    assert (len(nbr), len(edges), len(faces)) == (207, 965, 1040)
    return faces, edges, nbr


def rank(rows):
    basis = {}
    for r in rows:
        while r:
            k = r.bit_length()
            if k not in basis:
                basis[k] = r
                break
            r ^= basis[k]
    return len(basis)


def winding(faces, edges, nbr):
    index = {e: k for k, e in enumerate(edges)}

    def cycle(f):
        r = 0
        for a, b in zip(f, f[1:] + f[:1]):
            r ^= 1 << index[tuple(sorted((a, b)))]
        return r

    rim = cycle(RIM)
    rows = [cycle(f) for f in faces]
    assert rank(rows) == rank(rows + [rim]) == 757
    for i in range(5):
        reduced = [cycle(f) for f in faces
                   if not (CENTERS.intersection(f) and any(membership(w) == {i} for w in f))]
        assert (len(reduced), rank(reduced), rank(reduced + [rim])) == (1032, 754, 755)
        for z in CENTERS:
            w = U[i] if z == CENTER else U[i][5:] + U[i][:5]
            assert {v for v in nbr[z] if membership(v) == {i}} == {w}
        assert nbr[U[i]] & set(U) == {U[i-1], U[(i+1) % 5]}
    print('Triangle ranks 757 full, 754 to 755 for each of five deletions')


def planes():
    # Project cuts to the forced vertices, normalizing at r_0.
    core = RIM + [CENTER] + U
    l = [tuple(normalized(w)[i] for w in core) for i in range(20)]

    def plus(a, b):
        return tuple(i ^ j for i, j in zip(a, b))

    p = [frozenset([l[i-1], l[i], plus(l[i-1], l[i])]) for i in range(20)]
    assert len(set(l)) == len(set(p)) == 20
    assert all(len(q) == 3 and all(map(any, q)) for q in p)

    def owners(x):
        return [i for i, q in enumerate(p) if x in q]

    assert owners(l[4]) == [4, 5] and owners(l[7]) == [7, 8]
    for i in range(5):
        assert owners(plus(l[2*i-1], l[2*i])) == [2*i, 2*i+10]
    # The center begins with a at exactly the even indices in this phase.
    triples = set()
    for j in range(0, 10, 2):
        t = 2*j
        shift = plus(plus(l[t], l[t+1]), plus(l[(t+10) % 20], l[(t+11) % 20]))
        for offset in (4, 7):
            triples.add(plus(l[(t+offset) % 20], shift))
    assert len(triples) == 10
    print('20 distinct planes on the core, 10 distinct candidate cuts')


def reachable(start, allowed, nbr):
    assert start in allowed
    seen = {start}
    stack = [start]
    while stack:
        for v in (nbr[stack.pop()] & allowed) - seen:
            seen.add(v)
            stack.append(v)
    return seen


def neighborhood(nbr):
    allowed = {w for w in nbr if not membership(w) & {0, 1}}
    outer = []
    for i in [0, 1, 4]:
        options = allowed & nbr[U[i]] & nbr[U[(i+1) % 5]]
        assert not options.intersection(RIM + U + [CENTER])
        outer.append(options)
    assert outer == [{'dcbabdcaba', 'dcbabdcbab'}, {'bdcbabdcba'}, {'cbabdcbabd'}]
    table = RIM + [CENTER] + U + [min(t) for t in outer]
    assert len({row(w) for w in outer[0]}) == 1
    assert list(map(row, table)) == [
        '000100', '111001', '010111', '100000', '011011', '011011',
        '000111', '111000', '100111', '000000', '111100',
        '100100', '001011', '011010']
    allowed.update([CENTER, U[0], U[1]])
    assert len(allowed) == 116
    for i, counts in [(2, (31, 16, 101)), (4, (27, 15, 89))]:
        inside = {w for w in allowed if i in membership(w)}
        connected = reachable(CENTER, inside, nbr)
        allowed -= inside - connected
        assert (len(inside), len(connected), len(allowed)) == counts
    outside = allowed - {CENTER, U[0], U[1]}
    for k in (0, 3):
        zero = {w for w in outside if row(w)[k] == '0'}
        walk = reachable(U[3], zero, nbr)
        assert walk == {U[3], 'ababaabaaa', 'ababaabaab', 'baababaaaa',
                        'baabababaa', 'dcabadcaaa'}
        assert not walk.intersection(RIM)
    print('Word bounds 116 -> 101 -> 89. Both zero walks confined to six words')


def cycles(orbit, n):
    # Enumerate rim-normalized X columns. Prune by possible word prefixes.
    prefixes = {w[:i] for w in words() for i in range(1, 11)}

    def extend(partial, j):
        if j == 10:
            yield partial
            return
        rim = [1 + (j+i) % 5 for i in range(5)]
        for colouring in orbit:
            labels = [next(mask for mask in colouring if (mask >> i) & 1) for i in rim]
            if labels[0] != labels[2]:
                continue
            key = [labels[i] for i in (0, 1, 3, 4)]
            if set(key) != set(colouring):
                continue
            column = {i: 'abcd'[s] for s, mask in enumerate(key) for i in examples.vertices(mask)}
            new = [a + column[i] for i, a in enumerate(partial, 1)]
            if all(w in prefixes for w in new):
                yield from extend(new, j+1)

    yield from extend([''] * (n-1), 0)


def fixture(n, target):
    seed, data = examples.DATA[n]
    adj = examples.graph(n, [tuple(map(int, e.split('-'))) for e in data.split()])
    examples.sphere(adj)
    assert min(a.bit_count() for a in adj[6:]) >= 5
    assert all(adj[i+1] & (1 << (1 + (i+1) % 5)) for i in range(5))
    orbit = examples.kempe(adj, examples.from_word(seed))
    assert len(orbit) == 20
    disk = (1 << n) - 2
    for assignment in cycles(orbit, n):
        if CENTER not in assignment:
            continue
        profiles = list(map(states, assignment))
        colours = [examples.from_word(''.join('abcd'[2*a+b] for a, b in column))
                   for column in zip(*profiles)]
        if set(colours) == orbit:
            break
    else:
        raise AssertionError('No cycle found')
    assert assignment[:5] == RIM
    l = [sum(b << i for i, b in enumerate(column, 1))
         for column in zip(*map(normalized, assignment))]
    assert len(set(l)) == 20
    s = [l[2*j] ^ l[2*j+10] for j in range(5)]
    assert s == [l[2*j-1] ^ l[2*j+9] for j in range(5)]
    lengths = [sum((adj[v] & ~m).bit_count() for v in examples.vertices(m)) for m in s]
    assert sorted(lengths) == target
    hits = set()
    for j in range(0, 10, 2):
        if max(lengths[j % 5], lengths[(j+1) % 5]) > 8:
            continue
        diff = s[j % 5] ^ s[(j+1) % 5]
        for offset in (4, 7):
            x = l[(2*j + offset) % 20] ^ diff
            # Normalize at the rotated r_0. The primed bit starts with one.
            if ((x >> (1 + j % 5)) & 1) != (offset == 7):
                x ^= disk
            assert not list(examples.complete(adj, x))
            ys = list(examples.complete(adj, x | 1))
            assert len(ys) == 4
            hits.add(x ^ (disk if x & 2 else 0))
    assert len(hits) == (10 if max(lengths) == 8 else 6)
    print(n, 'lengths', lengths, 'guaranteed first cuts', len(hits))


def check():
    if not __debug__:
        raise RuntimeError('Run without -O')
    faces, edges, nbr = complex_data()
    winding(faces, edges, nbr)
    planes()
    neighborhood(nbr)
    for n in (67, 81, 87):
        fixture(n, [8]*4 + [14 if n == 87 else 8])


if __name__ == '__main__':
    check()
