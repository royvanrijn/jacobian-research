"""An exact two-row obstruction for five-cycle double covers. Python 3.10+."""
from itertools import combinations, product
from functools import reduce
from operator import xor

# Decimal masks of the two matchings on an edge, numbered 0,...,5.
WORD = (0, 1, 3, 2, 8, 6, 9, 7, 1, 2, 5, 8, 9, 6, 5, 7, 4, 3, 0, 4)
COLOURS = (0, 1, 2, 0, 1, 0, 1, 2, 3, 1, 2, 3, 2, 3, 0, 3, 0, 3, 1, 2)
K = ([(i, (i+1) % 20, (1 << (i % 2)) | (4 << COLOURS[i])) for i in range(20)]
     + [(i, 20+x, 60 ^ (4 << COLOURS[i]) ^ (4 << COLOURS[i-1]))
        for i, x in enumerate(WORD)]
     + [(20+i, 25+i, 3) for i in range(5)])
L = [
    (0, 1, 24), (1, 10, 3), (2, 10, 12), (2, 3, 17), (3, 4, 10),
    (0, 11, 6), (4, 11, 17), (0, 5, 33), (1, 6, 36), (2, 7, 34),
    (3, 8, 36), (4, 9, 36), (5, 7, 24), (6, 8, 10), (7, 12, 5),
    (9, 12, 10), (5, 13, 6), (8, 13, 17), (9, 6, 17), (10, 12, 48),
    (11, 13, 40),
]
TARGETS = ('00012', '00013', '00023', '00112', '00122', '00123', '00133')


def star(graph, v):
    return tuple(sorted(t for a, b, t in graph if v in (a, b)))


def check_graph(g, colouring=None):
    n = len(g)*2//3
    assert len({tuple(sorted((u, v))) for u, v, t in g}) == len(g)
    assert all(0 <= u < n and 0 <= v < n and u != v and 0 < t < 64
               and t.bit_count() == 2 for u, v, t in g)
    for i in range(n):
        assert len(star(g, i)) == 3 and reduce(xor, star(g, i)) == 63
        if colouring:
            assert len(g) == len(colouring)
            assert {c for (a, b, _), c in zip(g, colouring) if i in (a, b)} == set('123')
    for u, v in combinations(range(n), 2):
        left = set(range(n)) - {u, v}
        seen = {min(left)}
        for _ in range(n):
            seen |= {x for a, b, t in g if a in seen or b in seen
                     for x in (a, b) if x in left}
        assert seen == left


def project(g, z):
    # A six-cover row is the complement of the corresponding matching.
    return [reduce(xor, (int(x) for i, x in enumerate(z) if not t >> i & 1))
            for _, _, t in g]


def lift(g, z, w, forbid=0):
    """Choose one of ten pairs per edge. Optionally forbid one pair at 0."""
    by_value = [[(1 << i) | (1 << j) for i, j in combinations(range(5), 2)
                 if int(w[i]) ^ int(w[j]) == v] for v in range(4)]
    options = [by_value[v] for v in project(g, z)]
    size = len(g)*2//3
    used = [0]*size
    left = [3]*size
    answer = [0]*len(g)

    def visit(todo):
        if not todo:
            assert not any(used)
            return tuple(answer)
        e = min(todo, key=lambda i: (min(left[g[i][0]], left[g[i][1]]),
                                     len(options[i]), i))
        u, v, _ = g[e]
        for pair in options[e]:
            if 0 in (u, v) and pair == forbid:
                continue
            if any((left[x] == 1 and used[x] != pair)
                   or (left[x] == 2 and (used[x] ^ pair).bit_count() != 2)
                   for x in (u, v)):
                continue
            answer[e] = pair
            for x in (u, v):
                used[x] ^= pair
                left[x] -= 1
            r = visit(todo - {e})
            if r:
                return r
            for x in (u, v):
                used[x] ^= pair
                left[x] += 1
        return None

    return visit(set(range(len(g))))


def petersen():
    e = ([(i, (i+1) % 5) for i in range(5)] + [(i, 5+i) for i in range(5)]
         + [(5+i, 5+(i+2) % 5) for i in range(5)])
    ms = [m for m in combinations(range(15), 5) if len({v for i in m for v in e[i]}) == 10]
    assert len(ms) == 6
    g = [(a, b, sum(1 << j for j, m in enumerate(ms) if i in m))
         for i, (a, b) in enumerate(e)]
    check_graph(g)
    assert len({t for a, b, t in g}) == 15
    for number in (1, 2, 3):
        for subset in combinations(range(6), number):
            z = tuple(int(i in subset) for i in range(6))
            if number <= 2:
                # The two slots labelled 1 may not form a pair at the join.
                assert lift(g, z, '00011', forbid=24)
            else:
                assert lift(g, z, '00001')


def table(g, z):
    return tuple(i for i, w in enumerate(TARGETS, 1) if lift(g, z, w))


def verify():
    check_graph(K, '121212123123231323123333333312311122112312122')
    check_graph(L, '121213223333112132231')
    assert len({t for a, b, t in K}) == 15
    assert not set(star(K, 0)) & set(star(K, 2))
    assert set(TARGETS) == {
        min(''.join(sorted(str(x ^ c) for x in w)) for c in range(4))
        for w in product(range(4), repeat=5) if len(set(w)) >= 3}
    for z in ('120000', '000123', '001122', '001123'):
        assert table(K, z) == ()
    assert table(K, '000211') == (3,)
    assert table(L, '000112') == (5, 7)
    petersen()
    print('K and L: 3-connected, 3-edge-colourable, six-slot covers checked')
    print('42 projection tests: four empty rows, then {3} and {5,7}')
    print('Petersen: single-row tests passed at the specified join')


# Read each list of digits as a permutation sending local slots to global ones.
BLOCK = """
K543210 K512034 K325401 K432510 K504321 K043152 K132045
L452103 L543210 L543201 L543102 L532104 L432105 L542130
L542031 L541320 L541203 L541032 L540321 L540312 L540123
L531024 L530214 L431025 L430215 K534210 K524310 K425310
K415320 K305421 K215430 K205431 K105432
""".split()


def copy(piece):
    perm = tuple(map(int, piece[1:]))
    assert sorted(perm) == list(range(6))
    g = {'K': K, 'L': L}[piece[0]]
    return [(a, b, sum(1 << perm[j] for j in range(6) if t >> j & 1))
            for a, b, t in g]


def glue(gs):
    # Choose the lexicographically first join that leaves the entry intact.
    entry = None
    joins = []
    for g, h in zip(gs, gs[1:]):
        out, entry = next((u, v) for u in range(len(g)*2//3) if u != entry
                          for v in range(len(h)*2//3) if star(g, u) == star(h, v))
        joins.append((out, entry))
    return joins


def planes():
    # The affine group of F_2^2 is the full group of permutations of 4 letters.
    for z in product(range(4), repeat=6):
        if len(set(z)) >= 3 and sorted(set(z), key=z.index) == list(range(len(set(z)))):
            yield z


def verify_chain():
    gs = list(map(copy, BLOCK))
    assert len(gs) == 33 and sum(len(g)*2//3-2 for g in gs) == 636
    joins = glue(gs + gs)
    assert joins[:32] == joins[33:]
    assert joins[32] == (0, 2) and joins[:2] == [(0, 11), (1, 4)]
    assert not any({u, v} == {1, 11} for u, v, t in gs[1])
    assert len(list(planes())) == 155
    for z in planes():
        live = set(TARGETS)
        for g in gs:
            live = {w for w in live if lift(g, z, w)}
            if not live:
                break
        assert not live, (z, live)
    print('33 pieces: consecutive joins and the repeat join verified')
    print('155 formal planes, seven targets each: none survives')


if __name__ == '__main__':
    assert __debug__
    verify()
    verify_chain()
