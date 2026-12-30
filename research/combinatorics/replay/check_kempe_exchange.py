"""Finite certificates for KEMPE_EXCHANGE.md. Standard library only."""
from collections import Counter, defaultdict
from itertools import combinations

DISK = [
    (0, 1, 2), (2, 3, 0), (2, 4, 1), (2, 5, 3), (4, 2, 5), (5, 6, 4),
    (3, 5, 6), (6, 7, 3), (7, 3, 0), (1, 8, 4), (8, 4, 6), (7, 9, 6),
    (8, 6, 9), (8, 10, 1), (9, 8, 10), (7, 11, 9), (10, 9, 11),
    (7, 12, 0), (12, 7, 11), (10, 11, 12), (10, 13, 12), (12, 14, 0),
    (13, 10, 1), (1, 0, 14),
]
RIM = (1, 13, 12, 14)
X = '001001111010011'
# Each entry gives the direct target, the intermediate bit and the final target.
ROWS = {
    'left': ('103012322031023', X, '103012322031022'),
    'gap': ('103012322031022', X, '103012322031023'),
    'right': ('103220103213233', '001110001101111', '302110322130122'),
    'reverse': ('123001233012033', '010101011001011', '312001312032022'),
}


def components(edges, vertices=()):
    adj = defaultdict(set)
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    unseen = set(vertices) | adj.keys()
    while unseen:
        start = unseen.pop()
        part, stack = {start}, [start]
        while stack:
            new = adj[stack.pop()] & unseen
            unseen -= new
            part |= new
            stack.extend(new)
        yield part


def sphere(faces, no_separators):
    """Check links, Euler characteristic and, when needed, all triangles."""
    triangles = {frozenset(f) for f in faces}
    assert len(triangles) == len(faces) and all(len(f) == 3 for f in triangles)
    vertices = set.union(*map(set, faces))
    dual = defaultdict(list)
    for index, f in enumerate(faces):
        for edge in combinations(sorted(f), 2):
            dual[edge].append(index)
    assert all(len(e) == 2 for e in dual.values())
    assert len(dual) == 3 * len(vertices) - 6
    assert list(components(dual)) == [vertices]
    for v in vertices:
        link = [f - {v} for f in triangles if v in f]
        assert len(list(components(link))) == 1
        if no_separators:
            neighbours = sorted(set().union(*link))
            for i, j in combinations(neighbours, 2):
                if (i, j) in dual:
                    assert frozenset((i, j, v)) in triangles
    return {e: tuple(pair) for e, pair in dual.items()}


def cut(dual, bit):
    return {pair for (i, j), pair in dual.items() if bit[i] != bit[j]}


def factor(dual, bit):
    cycles = cut(dual, bit)
    degrees = Counter(v for e in cycles for v in e)
    assert degrees == Counter({v: 2 for pair in dual.values() for v in pair})
    return cycles


def odd_pair(dual, bit, mark):
    cycles = factor(dual, bit)
    odd = [part for part in components(cycles) if len(part) % 2]
    assert len(odd) == 2 and dual[mark] not in cycles
    assert all(len(set(dual[mark]) & part) == 1 for part in odd)
    return sorted(map(len, components(cycles)))


def high(word):
    return [int(c) >> 1 for c in word]


def count_changes(left, right):
    return len(list(components(left ^ right)))


def check_disk():
    rim = set(RIM)
    # Coning over the rim checks that its complement is a triangulated disk.
    cone = [(15, i, j) for i, j in zip(RIM, RIM[1:] + RIM[:1])]
    dual = sphere(DISK + cone, True)
    edges = {e for e in dual if 15 not in e}
    adj = [{j for e in edges if i in e for j in e if j != i} for i in range(15)]
    x = list(map(int, X))

    def parts(y, start=x):
        d = [a ^ b for a, b in zip(start, y, strict=True)]
        return list(components([e for e in edges if d[e[0]] == d[e[1]]], range(15)))

    def extensions(q):
        if len(q) == 15:
            yield [q[i] for i in range(15)]
            return
        i = max(set(range(15)) - q.keys(), key=lambda j: len(adj[j] & q.keys()))
        for c in sorted(set(range(4)) - {q[j] for j in adj[i] if j in q}):
            yield from extensions({**q, i: c})

    words = list(extensions(dict(zip(RIM[:3], [0, 1, 2]))))
    assert len(words) == 8
    for q in words:
        trapped = []
        for partner in (1, 2):
            closed = [s for s in parts([c not in (0, partner) for c in q]) if not rim & s]
            assert closed
            trapped.append(sorted(min(closed, key=lambda s: (len(s), min(s)))))
        print(''.join(map(str, q)), *trapped)

    # Index a boundary edge by its second vertex in cyclic order.
    def arcs(bit):
        internal = {e: ij for e, ij in dual.items() if max(ij) < len(DISK)}
        assert all(len({bit[i] for i in f}) == 2 for f in DISK)
        result = []
        for part in components(cut(internal, bit), range(len(DISK))):
            ends = [i for i in range(4) if bit[RIM[i]] != bit[RIM[i - 1]]
                    and dual[tuple(sorted((RIM[i], RIM[i - 1])))][0] in part]
            result.append((ends, len(part)))
        return sorted(result)

    assert arcs(x) == [([0, 3], 2), ([1, 2], 22)]
    for name, (q, middle, final) in ROWS.items():
        for word in (q, final):
            assert all(word[i] != word[j] for i, j in edges)
        assert [s for s in parts(high(q)) if not rim & s] == ([{5}] if name == 'reverse' else [])
        h = list(map(int, middle))
        if name in ('left', 'gap'):
            assert h == high(q) == high(final) == x
            continue
        assert arcs(h) == ([([0, 1], 24)] if name == 'right' else [([], 13), ([2, 3], 11)])
        for bit in (x, high(final)):
            groups = parts(bit, h)
            assert len(groups) == 2 and all(rim & s for s in groups)


def family(k):
    u, v, t, w = range(4)
    a = [t, *range(4, k + 3), w]
    b = [t, *range(k + 3, 2 * k + 2), w]
    labels = [dict() for _ in range(5)]
    faces = [(u, v, t), (u, v, w)]
    fresh = iter(range(2 * k + 2, 49 * k + 2))

    def insert(i, rim, row):
        mapping = dict(zip(RIM, rim, strict=True))
        for j in range(15):
            if j not in mapping:
                mapping[j] = next(fresh)
        faces.extend(tuple(mapping[j] for j in f) for f in DISK)
        # On an odd chain choose one contraction colouring defeating both bits.
        # Use the high bit before the central group, the low bit after it.
        centre = (k + 1) // 2
        d = rim[3]
        if d in a[1:-1]:
            colour = 2 if a.index(d) < centre else 1
        else:
            colour = 3
        near = ROWS['gap' if colour == 2 or (colour == 1 and i > centre) else 'left'][0]
        if i > centre:
            near = near.translate(str.maketrans('12', '21'))
        elif colour == 1:
            near = near.translate(str.maketrans('13', '31'))
        for label, word in zip(labels, (X, *ROWS[row], near), strict=True):
            for j, vertex in mapping.items():
                old = label.setdefault(vertex, int(word[j]))
                assert old == int(word[j])

    for i in range(1, k + 1):
        p, q, r = next(fresh), next(fresh), next(fresh)
        insert(i, (p, q, u, a[i - 1]), 'left' if i == 1 else 'gap')
        insert(i, (u, q, p, a[i]), 'left' if i == k else 'gap')
        insert(i, (p, r, v, b[i]), 'right')
        insert(i, (v, r, p, b[i - 1]), 'reverse')
        for j in (i - 1, i):
            if 0 < j < k:
                faces.append((p, a[j], b[j]))

    assert next(fresh, None) is None
    dual = sphere(faces, True)
    x, target, h, final, near = ([lab[i] for i in range(49 * k + 2)] for lab in labels)
    assert {e for e in dual if near[e[0]] == near[e[1]]} == {(u, v)}
    if k % 2 == 1 and k >= 3:
        for bit in (high(near), [c % 2 for c in near]):
            odd_pair(dual, bit, (u, v))
    assert odd_pair(dual, x, (u, v)) == [5, 5] + [10] * (k - 1) + [44] * (2 * k)
    start, middle = factor(dual, x), factor(dual, h)
    for colouring in (target, final):
        assert all(colouring[i] != colouring[j] for i, j in dual)
        assert all(len(s) % 2 == 0 for s in components(factor(dual, high(colouring))))
    direct, end = factor(dual, high(target)), factor(dual, high(final))
    assert count_changes(start, direct) == k + 1 and (0, 1) in direct
    assert count_changes(start, middle) == count_changes(middle, end) == 1
    assert (0, 1) in middle and (0, 1) not in end
    lengths = sorted(map(len, components(middle)))
    assert lengths == sorted([13, 44] * k + [41 * k])
    print(len(x), 'vertices, direct cost', k + 1, 'intermediate lengths', lengths)


def matchings(edges):
    adj = defaultdict(set)
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)

    def visit(todo):
        if not todo:
            yield set()
            return
        i = min(todo)
        for j in adj[i] & todo:
            for tail in visit(todo - {i, j}):
                yield tail | {(i, j)}

    yield from visit(set(adj))


def double():
    # The open disk has boundary 12,7,10. Double it, reversing 12 and 7.
    block = [
        (0, 1, 2), (2, 3, 0), (3, 4, 0), (4, 0, 1), (4, 5, 1),
        (3, 6, 4), (6, 4, 5), (2, 7, 3), (7, 3, 6), (1, 8, 2),
        (8, 2, 7), (5, 9, 1), (9, 1, 8), (9, 10, 8), (10, 8, 7),
        (5, 11, 9), (11, 9, 10), (11, 12, 10), (5, 11, 12), (6, 5, 12),
        (12, 6, 13), (7, 6, 13), (12, 7, 13),
    ]
    private = sorted(set(range(14)) - {12, 7, 10})
    mirror = {**dict(zip(private, range(14, 25), strict=True)), 12: 7, 7: 12, 10: 10}
    dual = sphere(block + [tuple(mirror[i] for i in f) for f in block], False)
    word = '10302132120320'
    word += ''.join(word[i] for i in private)
    good = '12030312301203'
    assert all(good[i] != good[j] for i, j in dual if i < 14 and j < 14)
    assert (good[12], good[7], good[10]) == ('0', '2', '1')
    mark = (7, 12)
    assert {e for e in dual if word[e[0]] == word[e[1]]} == {mark}
    x = high(word)
    assert odd_pair(dual, x, mark) == [3, 3, 40]
    edges = set(dual.values())
    start = edges - factor(dual, x)
    counts = Counter()
    total = 0
    for target in matchings(edges):
        total += 1
        if all(len(c) % 2 == 0 for c in components(edges - target)):
            counts[dual[mark] in target, count_changes(start, target)] += 1
    print('25 vertices, perfect matchings', total, 'successful by (retains e, cycles)', dict(counts))
    assert total == 1084
    assert {k: n for (keep, k), n in counts.items() if keep} == {2: 1, 3: 8, 4: 18, 5: 8, 6: 1}
    assert {k: n for (keep, k), n in counts.items() if not keep} == {2: 40, 3: 10, 4: 10}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    double()
    check_disk()
    for size in (1, 2, 3, 4, 5):
        family(size)
