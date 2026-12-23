"""Verify the common cycle on both graphs and the ten split tests. Python 3."""

# The pair of slots on each edge, as a six-bit mask. Three blocks of 26 edges.
LABELS = (
    48, 12, 3, 3, 48, 48, 48, 12, 12, 3, 40, 3, 3, 20, 48, 48, 40, 12, 3, 3, 12, 3, 20, 40, 12, 12,
    9, 18, 48, 36, 33, 5, 3, 10, 24, 20, 48, 3, 3, 12, 20, 20, 48, 40, 3, 3, 40, 34, 12, 17, 6, 40,
    36, 9, 24, 18, 48, 34, 33, 5, 12, 10, 20, 3, 3, 40, 40, 40, 20, 20, 3, 3, 20, 17, 40, 6, 3, 20,
)
X = 0xA0010A704900F12C1F3
EXPECTED = {19: 15, 21: 4, 22: 29, 25: 30, 26: 8, 28: 16}


def graph(crossed):
    # W in outer-cycle, spoke, inner-star order, deleting vertices 0 and 1.
    w = [(0, 1), (1, 2), (0, 5), (1, 6), (2, 7),
         (3, 5), (4, 6), (5, 7), (6, 3), (7, 4)]
    for x in (0, 17, 34):
        for z in (x, x+8):
            for a, b in w:
                yield z+a, z+b
        yield x+4, x+10
        yield x+3, x+16
        yield x+16, x+8
        yield x+16, 51
        y = (x+17) % 51
        a, b = (12, 2) if crossed and x == 0 else (2, 12)
        yield x, y+a
        yield x+11, y+b


# A second cover for each of the two graphs. All ten splits work separately.
SEPARATE = (
    (
        6, 48, 40, 9, 10, 3, 18, 20, 36, 33, 24, 33, 3, 6, 18, 20, 48, 40, 9, 5, 12, 24, 36, 3, 17, 34,
        48, 12, 12, 3, 34, 34, 48, 17, 12, 12, 20, 40, 9, 3, 20, 20, 20, 34, 40, 9, 3, 17, 34, 12, 3, 3,
        48, 12, 10, 3, 48, 48, 48, 5, 12, 10, 33, 24, 18, 6, 34, 36, 40, 9, 17, 20, 5, 3, 12, 48, 5, 10,
    ),
    (
        6, 48, 40, 9, 10, 3, 18, 20, 36, 33, 24, 33, 3, 6, 18, 20, 48, 40, 9, 5, 12, 24, 36, 3, 17, 34,
        48, 12, 12, 3, 17, 17, 48, 34, 12, 12, 40, 20, 6, 3, 40, 40, 40, 17, 20, 6, 3, 34, 17, 12, 3, 3,
        48, 12, 10, 3, 48, 48, 48, 5, 12, 10, 33, 24, 18, 6, 34, 36, 40, 9, 17, 20, 5, 3, 12, 48, 5, 10,
    ),
)


def cover(crossed, labels):
    edges = list(graph(crossed))
    assert len(edges) == len(labels) == 78
    assert set(labels) == {i for i in range(64) if i.bit_count() == 2}
    incident = [[j for j, edge in enumerate(edges) if v in edge] for v in range(52)]
    for ids in incident:
        a, b, c = (labels[j] for j in ids)
        assert a | b | c == 63
    # Row i is the complement of the i-th matching.
    rows = [sum(1 << j for j, p in enumerate(labels) if not (p >> i & 1))
            for i in range(6)]
    span = [0]
    for row in rows[:5]:
        span += [s ^ row for s in span]
    assert len(set(span)) == 32 and span[-1] == rows[-1]


    return edges, incident, rows, span


def five_cover(split, z, incident, rows):
    a, b, c = [row for i, row in enumerate(rows) if split >> i & 1]
    five = [a ^ z, b ^ z, c ^ z, a ^ b ^ c, z]
    assert all(sum(y >> j & 1 for y in five) == 2 for j in range(78))
    assert all(sum(y >> j & 1 for j in ids) % 2 == 0
               for ids in incident for y in five)


def check(crossed):
    _, incident, rows, span = cover(crossed, LABELS)
    assert X >> 78 == 0 and X not in span
    assert all(sum(X >> j & 1 for j in ids) % 2 == 0 for ids in incident)
    hits = {}
    for split in range(32):  # use the shore missing slot six
        if split.bit_count() != 3:
            continue
        for change, shift in enumerate(span):
            z = X ^ shift
            if any((z >> j & 1) != int(not (p & split))
                   for j, p in enumerate(LABELS) if p & split in (0, p)):
                continue
            assert split not in hits
            hits[split] = change
            five_cover(split, z, incident, rows)
    assert hits == EXPECTED
    print("crossed" if crossed else "straight", "split -> change", hits)


def solutions(edges, labels, split):
    # A crossing edge has a free bit until we impose vertex parities.
    fixed = 0
    adj = [[] for _ in range(52)]
    free = set()
    for j, ((a, b), p) in enumerate(zip(edges, labels, strict=True)):
        if not (p & split):
            fixed |= 1 << j
        elif p & split != p:
            adj[a].append((b, j))
            adj[b].append((a, j))
            free.add(j)
    seen, tree = set(), []
    for root in range(52):
        if root in seen:
            continue
        seen.add(root)
        todo = [root]
        while todo:
            u = todo.pop()
            for v, j in adj[u]:
                if v not in seen:
                    seen.add(v)
                    tree.append((v, j))
                    free.remove(j)
                    todo.append(v)
    free = sorted(free)
    incidence = [1 << u | 1 << v for u, v in edges]
    for bits in range(1 << len(free)):
        z = fixed | sum(1 << j for i, j in enumerate(free) if bits >> i & 1)
        odd = 0
        for j, boundary in enumerate(incidence):
            if z >> j & 1:
                odd ^= boundary
        for v, j in reversed(tree):
            if odd >> v & 1:
                z |= 1 << j
                odd ^= incidence[j]
        if not odd:
            yield z


def check_separate(crossed):
    labels = SEPARATE[crossed]
    edges, incident, rows, span = cover(crossed, labels)
    counts, cosets = [], set()
    for split in range(32):
        if split.bit_count() != 3:
            continue
        count = 0
        for z in solutions(edges, labels, split):
            assert all((z >> j & 1) == int(not (p & split))
                       for j, p in enumerate(labels) if p & split in (0, p))
            five_cover(split, z, incident, rows)
            key = min(z ^ y for y in span)
            assert key not in cosets
            cosets.add(key)
            count += 1
        counts.append(count)
    expected = [1, 1, 1, 8, 1, 2, 128, 8, 256, 1]
    if crossed:
        expected[2:4] = [8, 1]
    assert counts == expected and len(cosets) == 407
    print("separate", counts, "distinct cosets", len(cosets))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for crossed in (False, True):
        check(crossed)
        check_separate(crossed)
