"""A trapped Kempe class whose entire binary span fails.

Run with CPython 3.12 from the repository root, without -O. The six original
edge lists and their first seeds are in check_kempe_cuts.py.
"""
from collections import Counter
from itertools import combinations

import check_kempe_cuts as cuts


def fixture(n):
    word, data = cuts.DATA[n]
    adj = cuts.graph(n, [tuple(map(int, e.split('-'))) for e in data.split()])
    cuts.sphere(adj)
    return adj, cuts.from_word(word)


def generators(orbit):
    return {a | b for c in orbit for a, b in combinations(c[1:], 2)}


def columns(orbit, n):
    return [None] + [tuple(next(k for k, m in enumerate(c) if m >> i & 1)
                           for c in orbit) for i in range(1, n)]


def modified_disk(large):
    adj, seed = fixture(142)

    def face(*args):
        return tuple(sorted(args))

    faces = {face(i, j, k) for i in range(len(adj)) for j in cuts.vertices(adj[i])
             for k in cuts.vertices(adj[i] & adj[j]) if i < j < k}
    assert len(faces) == 280
    orbit = sorted(cuts.kempe(adj, seed))
    assert len(orbit) == 20
    colours = columns(orbit, len(adj))

    def fourth(i, j, k):
        a, b, c = colours[i], colours[j], colours[k]
        assert all(len(set(t)) == 3 for t in zip(a, b, c))
        return tuple(x ^ y ^ z for x, y, z in zip(a, b, c))

    def stack(i, j, k):
        assert min(i, j, k) > 0
        faces.remove(face(i, j, k))
        w = len(colours)
        colours.append(fourth(i, j, k))
        faces.update((face(i, j, w), face(j, k, w), face(k, i, w)))
        return w

    def split(i, j, k, large=False):
        assert j > 5 and i and k and i != k
        link = {}
        for f in faces:
            if j in f:
                a, b = set(f) - {j}
                link.setdefault(a, set()).add(b)
                link.setdefault(b, set()).add(a)
        assert all(len(s) == 2 for s in link.values())
        walk = [i]
        while len(walk) < len(link):
            walk.append(min(link[walk[-1]] - set(walk)))
        assert i in link[walk[-1]] and k in link and k not in link[i]
        p = walk.index(k)
        copy = len(colours)
        colours.append(colours[j])
        for a, b in zip(walk, walk[1:p+1]):
            faces.remove(face(a, b, j))
            faces.add(face(a, b, copy))

        w = len(colours)
        if not large:
            colours.append(fourth(i, j, k))
            faces.update(face(w, r, s) for r in (i, k) for s in (j, copy))
            return w

        # Icosahedron minus the edge 0--2. The two missing faces leave
        # the boundary (0,1,2,3) = (i,j,k,copy).
        vertices = [i, j, k, copy] + list(range(w, w+8))
        palette = [colours[i], colours[j], colours[k], fourth(i, j, k)]
        colours.extend(palette[t] for t in (2, 3, 3, 0, 3, 0, 2, 1))
        for r in range(5):
            s = (r+1) % 5
            local = [(11, r+6, s+6), (r+1, s+1, r+6), (r+6, s+6, s+1)]
            if r >= 2:
                local.append((0, r+1, s+1))
            for f in local:
                faces.add(face(*(vertices[t] for t in f)))

    copies = []
    for i in range(5):
        c, b = 47+i, 67+(i+1) % 5
        p = stack(c, 37+i, 52+i)
        s = split(c, b, b+20)
        t = stack(c, b, s)
        copies.append(len(colours))
        split(p, c, t, large)
    for i, b in enumerate(copies):
        a, c, e, f, g = 37+i, 57+i, 72+i, 87+i, 112+(i+1) % 5
        p = split(b, c, e)
        x = stack(b, c, p)
        left = split(a, b, x)
        r = split(e, f, g)
        y = split(p, e, r)
        h = split(x, p, y)
        split(left, x, h, large)

    n = len(colours)
    assert n == (307 if large else 237) and len(faces) == 2*n-4
    edges = Counter(e for f in faces for e in combinations(f, 2))
    assert len(edges) == 3*n-6 and set(edges.values()) == {2}
    adj = cuts.graph(n, edges)
    cuts.sphere(adj)
    assert min(map(int.bit_count, adj)) == (5 if large else 4)
    lifts = {cuts.from_word(''.join('abcd'[j] for j in c))
             for c in zip(*colours[1:])}
    assert lifts == cuts.kempe(adj, min(lifts)) and len(lifts) == 20
    return adj, lifts, sorted(faces)


def check_patch():
    edges = [(0, i) for i in range(1, 6)] + [(i, 11) for i in range(6, 11)]
    for i in range(5):
        edges.extend([(i+1, 1+(i+1)%5), (i+6, 6+(i+1)%5),
                      (i+1, i+6), (i+1, 6+(i-1)%5)])
    graph = cuts.graph(12, [tuple(sorted(z)) for z in edges])
    cuts.sphere(graph)
    labels = [0, 1, 2, 1, 2, 3, 3, 0, 3, 0, 2, 1]
    assert all(labels[i] != labels[j] for i, j in edges)
    for pair in combinations(range(4), 2):
        mask = sum(1 << i for i, c in enumerate(labels) if c in pair)
        assert len(list(cuts.components(graph, mask))) == 1
        assert sum(1 for i, j in edges if labels[i] in pair and labels[j] in pair) == 5
    assert (graph[6] >> 7) & 1 and (graph[6] >> 10) & 1 and not (graph[7] >> 10) & 1
    assert len({labels[i] for i in (7, 6, 10)}) == 3


def initial(n):
    adj, seed = fixture(n)
    orbit = sorted(cuts.kempe(adj, seed))
    dist = cuts.distances(orbit)
    good = {z: length for x, length in dist.items() for z in (x, x+1)
            if next(cuts.complete(adj, z), None) is not None}
    assert len(orbit) == 20 and Counter(good.values()) == {3: 10, 5: 10}
    return adj, orbit, good


def stability():
    adj, orbit, _ = initial(137)
    labels = columns(orbit, len(adj))
    delta = {(i, j): tuple(a ^ b for a, b in zip(labels[i], labels[j]))
             for i in range(1, len(adj)) for j in cuts.vertices(adj[i]) if i < j}
    vectors = set(delta.values())
    compatible = {frozenset((a, b)) for a, b in combinations(vectors, 2)
                  if all(x != y for x, y in zip(a, b))}
    realised = set()
    for i, j in delta:
        for k in cuts.vertices(adj[i] & adj[j]):
            if j < k:
                tri = (delta[i, j], delta[j, k], delta[i, k])
                realised.update(frozenset(pair) for pair in combinations(tri, 2))
    assert len(vectors) == 45 and len(compatible) == 90 and realised == compatible
    assert (6, 7) in delta and (7, 12) in delta and (6, 12) not in delta
    assert frozenset((delta[6, 7], delta[7, 12])) in compatible
    print(137, len(vectors), len(compatible), len(realised))


def exclusions():
    _, _, good = initial(142)

    def rejected(z, a, b, c, d):
        return not ((z >> a ^ z >> b) & 1 or (z >> c ^ z >> d) & 1)

    first = [(37+i, 52+i, 47+i, 87+(i+1) % 5) for i in range(5)]
    second = [(37+i, 47+i, 87+i, 112+(i+1) % 5) for i in range(5)]
    for tests, expected in ((first, {3: 5, 5: 5}), (second, {})):
        losses = [{z for z in good if rejected(z, *t)} for t in tests]
        assert all(Counter(good[z] for z in loss) == {3: 1, 5: 2} for loss in losses)
        good = {z: d for z, d in good.items() if not any(z in loss for loss in losses)}
        assert Counter(good.values()) == expected
        print(142, 'remaining after five tests', Counter(good.values()))


# Full colourings independent of the chosen disk class. Bit i is vertex i.
FULL = {
    237: (0x132c32cccb26e6dac749d147de49a3aadd1688dfdda411675c126d964ba5,
          0x6755bad96734ab75ae2b76ac3d97cac1ed804edb6922874454ba0db06b4),
    307: (0x1699634b2cd49961f1b9d0ed62b774526d487a2b7de49a3aadd1688dfdda411675c126d964ba5,
          0x3c33ad45babc32ccb4d2b45babc2ea452cd2eb3c2c3d97cac1ed804edb6922874454ba0db06b4),
}


def exhaustive(large):
    adj, orbit, faces = modified_disk(large)
    n = len(adj)
    all_bits = (1 << n)-1
    x, y = FULL[n]
    assert (x | y) <= all_bits and not (x | y) & 2
    assert all(((x >> i ^ x >> j) | (y >> i ^ y >> j)) & 1
               for i in range(n) for j in cuts.vertices(adj[i]))
    dist = cuts.distances(orbit)
    assert len(generators(orbit)) == 35 and len(dist) == 2**14
    assert Counter(dist.values()) == dict(enumerate([1, 35, 485, 3100, 7525, 4658, 565, 15]))
    triangles = [sum(1 << i for i in f) for f in faces]
    odd = sum(1 << i for i, a in enumerate(adj) if a.bit_count() % 2)
    survivors = Counter()
    for t, length in dist.items():
        for z in (t, t+1):
            assert next(cuts.complete(adj, z), None) is None
            if any(z & m in (0, m) for m in triangles):
                continue
            survivors[length] += 1
            assert sum((part & odd).bit_count() % 2 for side in (z, all_bits ^ z)
                       for part in cuts.components(adj, side)) == 2
    assert survivors == {1: 20, 3: 10}
    print(n, len(orbit), len(dist), 2*len(dist), survivors, 'no successful lift')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check_patch()
    stability()
    exclusions()
    exhaustive(False)
    exhaustive(True)
