"""Exact checks for KEMPE_COMPATIBILITY.md. CPython 3.12.3, no solver."""
from collections import Counter
from functools import cache
from itertools import product

from check_kempe_five import (
    PALETTE, RIM, annulus, differences, digits, fills, high, merge, names,
    proper, replace, star_test, switches, test_exterior, verify_surface,
)

# Lengths, second ring, low and high partitions, surviving sum partition.
ROWS = [
    ('11122', '3213132', '0122221', '0012100', '0112131'),
    ('12211', '2121313', '0102222', '0102030', '0000121'),
    ('13111', '2101213', '0123211', '0111020', '0012221'),
    ('13111', '2120213', '0122211', '0121030', '0001221'),
    ('22111', '2321213', '0121311', '0001210', '0122221'),
]


def bits(row):
    return tuple(map(int, row))


def swap(w):
    return tuple((a >> 1) + 2 * (a & 1) for a in w)


def view(w, k):
    return swap(w) if k == 1 else w


@cache
def inner(s, old, rim):
    """Test new colours and exterior difference blocks on the second ring."""
    n = len(old)
    x = high(rim) + (1,)
    edges = ([(n + i, j) for i, j in annulus(s)] +
             [(n + i, n + (i + 1) % 5) for i in range(5)] +
             [(n + i, n + 5) for i in range(5)])

    @cache
    def accept(w, p):
        delta = differences(high(old), high(w))
        for z in fills(s, x[:5], w):
            if len(set(merge(delta + differences(x, z), p, edges))) == 2:
                return True
        return False

    return accept


def check_third():
    possible = set()
    for i, (shape, word, lo, hi, last) in enumerate(ROWS, 1):
        s, w = bits(shape), bits(word)
        for k, expected in ((1, lo), (2, hi)):
            assert star_test(s, view(w, k), view(RIM, k)) == [bits(expected)]
        for options in switches(w, 3):
            part = digits(options[-1][1])
            assert (i, part) not in possible
            possible.add((i, part))
            for k in (1, 2):
                accept = inner(s, view(w, k), view(RIM, k))

                def works(new, p):
                    return all(any(accept(t, p) for t, _ in group)
                               for group in switches(view(new, k), 1))

                assert any(works(new, p) for new, p in options) == (part != last)
    assert len(possible) == 13
    return possible


def replace_one(old, i, c, accept):
    """Expose the single new neighbour of a second-ring vertex."""
    n = len(old)
    new = replace(old, i, c)
    incident = [(i - 1) % n, i, (i + 1) % n]

    @cache
    def test(w, p):
        for a in set(PALETTE) - {w[j] for j in incident}:
            d = differences(high(new + (old[i],)), high(w + (a,)))
            groups = merge(d, p, [(j, n) for j in incident])
            if groups.count(groups[i]) == 1:
                continue
            if accept(replace(w, i, a), names(replace(groups[:n], i, groups[n]))):
                return True
        return False

    return not test_exterior(new, test, True)


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(1, n - k + 2):
            for tail in compositions(n - i, k - 1):
                yield (i,) + tail


def words(rim, sizes):
    choices = [set(PALETTE) for _ in range(sum(sizes))]
    for i, j in annulus(sizes):
        choices[j].discard(rim[i])

    def extend(prefix):
        if len(prefix) == len(choices):
            if prefix[0] != prefix[-1]:
                yield prefix
            return
        for c in choices[len(prefix)]:
            if not prefix or c != prefix[-1]:
                yield from extend(prefix + (c,))

    yield from extend(())


def layer(old, sizes, outer, accept):
    n = len(outer)
    edges = ([(n + i, n + (i + 1) % 7) for i in range(7)] +
             [(n + i, j) for i, j in annulus(sizes)])
    contacts = [{j for i, j in annulus(sizes) if i == k} for k in range(7)]

    @cache
    def test(w, p):
        choices = [set(PALETTE) - {w[j] for j in row} for row in contacts]
        for u in product(*choices):
            if not proper(u):
                continue
            d = differences(high(outer + old), high(w + u))
            groups = merge(d, p, edges)
            if set(groups) == set(groups[n:]) and accept(u, names(groups[n:])):
                return True
        return False

    return not test_exterior(outer, test, True)


def check_layers():
    counts = Counter()
    for i, (shape, word, *_) in enumerate(ROWS, 1):
        s, w = bits(shape), bits(word)
        accepts = [inner(s, view(w, k), view(RIM, k)) for k in (1, 2)]
        hits = Counter(j for _, j in annulus(s))
        for j in range(7):
            if hits[j] != 2:
                continue
            for c in set(PALETTE) - {w[j - 1], w[j], w[(j + 1) % 7]}:
                ok = [replace_one(view(w, k), j, view((c,), k)[0], accepts[k - 1])
                      for k in (1, 2)]
                assert any(ok)
                counts[i, 1] += 1
        for n in range(7, 11):
            for sizes in compositions(n, 7):
                for v in words(w, sizes):
                    for k in (1, 2):
                        assert layer(view(w, k), sizes, view(v, k), accepts[k - 1])
                    counts[i, n] += 1
        row = tuple(counts[i, j] for j in (1, 7, 8, 9, 10))
        print('Row', i, 'single neighbour and lengths 7 through 10', row)
        assert row[1:] == ((8, 114, 910, 5404) if i in (3, 4) else (4, 66, 546, 3540))
        assert row[0] == (6 if i in (3, 4) else 7)


def indices(s):
    return tuple(ord(c) - ord('a') for c in s)


GRAPH = 'bcdef,afghijkc,abkld,aclme,admnf,aenopgb,bfpqh,bgqri,bhrsj,bistk,bjtulc,ckuvmd,dlvne,emvof,fnvwp,fowqg,gpwxrh,hqxsi,irxtj,jsxuk,ktxwvl,luwonm,ovuxqp,qwutsr'
DATA = """
1 0110203 r hisxq gbjtuwp 32101030310323121-031032
1 0110232 r hisxq gbjtuwp 12303030310212121-031032
1 0112103 m denvl cafowuk 203031312321-03203103212
1 0112131 m denvl cafowuk 203031312321-03203013212
1 0112321 m nedlv ofackuw 103032321312-03103203121
2 0000102 m dlvne ackuwof 201013123123-21201031032
2 0000121 m dlvne ackuwof 201013132123-21201031032
3 0010002 e nfadm vopgbcl 0212-3130103101021321230
3 0012221 e nfadm vopgbcl 0212-3130103101021231230
4 0001002 e afnmd cbgpovl 0121-3230203202012312130
4 0001221 e afnmd cbgpovl 0121-3230203202012132130
5 0100002 m vlden owukcaf 102023213213-12102032031
5 0122221 m vlden owukcaf 102023231213-12102032031
"""
TARGET = "012123030303010212121230"


def check_triples():
    remaining = check_third()
    rings = [indices(row) for row in GRAPH.split(',')]
    faces = {tuple(sorted((i, r[t - 1], j)))
             for i, r in enumerate(rings) for t, j in enumerate(r)}
    adj = verify_surface(faces)
    assert adj == list(map(set, rings)) and len(adj) == 24
    edges = [(i, j) for i, row in enumerate(adj) for j in row if i < j]
    target = bits(TARGET)
    assert all(target[i] != target[j] for i, j in edges)

    def cut(w, k):
        return tuple((a & k).bit_count() % 2 for a in w)

    for line in DATA.strip().splitlines():
        case, part, vertex, rim, outer, colours = line.split()
        row = int(case)
        remaining.remove((row, part))
        s, w, low, high_part, _ = ROWS[row - 1]
        v, = indices(vertex)
        r, t = indices(rim), indices(outer)
        assert len({v, *r, *t}) == 13 and colours[v] == '-'
        old = bits(colours.replace('-', '3'))
        disk = [(i, j) for i, j in edges if v not in (i, j)]
        ext = [(i, j) for i, j in disk if i not in r and j not in r]
        assert all(old[i] != old[j] for i, j in disk)
        assert adj[v] == set(r) and tuple(old[j] for j in r) == RIM
        for j, u in enumerate(r):
            contacts = {t[b] for a, b in annulus(bits(s)) if a == j}
            assert adj[u] == contacts | {v, r[j - 1], r[(j + 1) % 5]}
        assert all(t[j - 1] in adj[u] for j, u in enumerate(t))
        assert tuple(old[j] for j in t) == bits(w)
        for k, expected in enumerate((low, high_part, part), 1):
            x = cut(old, k)
            p = merge(x, (), ext)
            assert digits(names(p[j] for j in t)) == expected
            if k == 3:
                continue
            a, b = [j for j in r if x[j]]
            p = merge(x, (), disk)
            assert p[a] == p[b]
            for h in (1, 2, 3):
                d = differences(x, cut(target, h))
                if d[a] == d[b] != d[v] and len(set(merge(d, (), edges))) == 2:
                    break
            else:
                raise AssertionError((line, k))
    assert not remaining
    print('13 triples on 24 vertices, all 26 starts repaired by one colouring')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    check_triples()
    check_layers()
