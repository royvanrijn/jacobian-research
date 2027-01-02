"""Finite checks for FIVE_FLOW_RESISTANCE.md. Use standard Python with assertions."""
from itertools import product, combinations
from pathlib import Path


def bounds():
    for r in range(5):
        for a, b, c in product(range(9), repeat=3):
            if a+b+c == r:
                assert a+b+c-max(a, b, c) <= 2
    failures = []
    for k in range(2, 11):  # bridgeless
        for d in range(1, k+1):
            if (k-d) % 2 or 5*d <= 3*k:
                continue
            for t, j, u in product(range(5), range(k+1), range(k+1)):
                if 2*d-k == 2-t-j-2*u:
                    failures.append((k, d, t, j, u))
    assert failures == [(2, 2, 0, 0, 0), (6, 4, 0, 0, 0)]
    # Only the support and parity of contact numbers matter.
    links = list(product(range(2), range(2, 4)))
    allowed = []
    for counts in product(range(3), repeat=4):  # 2 denotes positive even
        if any(sum(k for e, k in zip(links, counts) if v in e) % 2 == 0
               for v in range(4)):
            continue
        if any(k == 2 for k in counts):
            for e, k in zip(links, counts):
                if k == 2:
                    for v in e:
                        assert sorted(j for pair, j in zip(links, counts) if v in pair) == [1, 2]
            continue
        allowed.append(counts)
    assert sorted(allowed) == [(0, 1, 1, 0), (1, 0, 0, 1)]


def step(x, i):
    return 9*(x//9)+(x+i) % 9


def inputs():
    directory = Path(__file__).resolve().parents[1]
    for name in ['LABELS', None, 'TRANSVERSALS']:
        if name:
            data = (directory / f'FIVE_FLOW_{name}.md').read_text(encoding='utf-8')
            order = list(map(int, data.split('~~~text')[1].split('~~~')[0].split()))
        else:
            p = (0, 2, 4, 1, 7, 5, 8, 6, 3)
            i = x = 0
            order = []
            for _ in range(54):
                order.append(9*i+x)
                i, x = (i+1) % 6, (p[x]+5*(i == 5)) % 9
        assert sorted(order) == list(range(54))
        yield order


def edge(x, y):
    return tuple(sorted((x, y)))


def recolour(order, phase, P, paths, pairs):
    def validate(zeros):
        incident = [[] for _ in range(108)]
        assert len(colours) == 162
        assert list(colours.values()).count(0) == zeros
        for (u, v), k in colours.items():
            for z in [u, v]:
                incident[z].append(k)
        assert all(len(s) == 3 and len(set(s) - {0}) == sum(k != 0 for k in s)
                   for s in incident)

    def switch(path, other):
        for i, (x, y) in enumerate(zip(path, path[1:])):
            assert colours[edge(x, y)] == (other if i % 2 else 1)
            colours[edge(x, y)] = 1 if i % 2 else other

    colours = {edge(u, 54+i): 1 for i, u in enumerate(order)}
    for j in range(54):
        colours[edge(54+j, 54+(j+1) % 54)] = 2 if j % 2 == phase else 3
    for i in range(6):
        a, t = pairs.get(i, (9*i, 9*i+1))
        assert a//9 == t//9 == i and t in (step(a, 1), step(a, -1))
        for j in range(9):
            e = edge(step(a, j), step(a, j+1))
            colours[e] = 0 if e == edge(a, t) else (2 if j % 2 else 3)
    validate(6)
    switch(P, 2)
    validate(6)
    for path in paths:
        switch(path, 3)
    validate(6)
    for x in (P[0], P[-1]):
        a, t = pairs[x//9]
        assert a == x and colours[edge(a, t)] == 0
        colours[edge(a, t)] = 1
    validate(4)


def trials(order):
    counts = [0, 0]
    for phase in (0, 1):
        def path(i):
            return (order[i], 54+i, 54+(i+1) % 54, order[(i+1) % 54])
        reverse = {p[0]: p for i in range(1-phase, 54, 2)
                   for p in (path(i), path(i)[::-1])}
        for i in range(phase, 54, 2):
            P = path(i)
            a, b = P[0], P[-1]
            if a//9 == b//9:
                continue
            for s, t in product((-1, 1), repeat=2):
                u, v = step(a, s), step(b, t)
                first, second = reverse[u], reverse[v]
                pairs = {a//9: (a, u), b//9: (b, v)}
                if first[-1] == v:
                    paths = [first]
                else:
                    z, w = first[-1], second[-1]
                    if len({a//9, b//9, z//9, w//9}) < 4:
                        continue
                    paths = [first, second]
                    for x in (z, w):
                        pairs[x//9] = (step(x, 1), x)
                if len(set().union(P, *paths)) < len(P)+sum(map(len, paths)):
                    continue
                recolour(order, phase, P, paths, pairs)
                counts[len(paths)-1] += 1
    return tuple(counts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    bounds()
    results = [trials(order) for order in inputs()]
    assert results == [(0, 181), (0, 216), (0, 186)]
    control = [0, 9, 2, 1, 10]
    assert trials(control+[x for x in range(54) if x not in control])[0] > 0
    print('one path and two paths, by graph:', results)
