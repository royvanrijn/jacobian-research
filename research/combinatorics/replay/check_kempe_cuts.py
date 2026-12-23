"""Kempe changes and binary cuts. Python >= 3.10, standard library, run without -O.

Each vertex set has bit i for vertex i. Fix the bit at vertex 1 to zero
to divide out complementation. The disk omits vertex 0.
"""
from collections import Counter
from itertools import combinations, product


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def components(adj, mask):
    while mask:
        layer = mask & -mask
        comp = 0
        while layer:
            mask ^= layer
            comp |= layer
            neighbors = 0
            for i in vertices(layer):
                neighbors |= adj[i]
            layer = mask & neighbors
        yield comp


def graph(n, edges):
    adj = [0]*n
    for i, j in edges:
        assert 0 <= i < j < n and not adj[i] >> j & 1
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def sphere(adj):
    n = len(adj)
    assert adj[0] == 62 and sum(x.bit_count() for x in adj) == 6*n-12
    assert len(list(components(adj, (1 << n)-1))) == 1
    for i, mask in enumerate(adj):
        # Induced links are cycles. Every edge away from 0 lies on
        # at least one triangle away from 0.
        assert len(list(components(adj, mask))) == 1
        for j in vertices(mask):
            assert (mask & adj[j]).bit_count() == 2


def canonical(colours):
    return tuple(sorted(colours, key=lambda x: x & -x))


def from_word(word):
    return canonical([sum(1 << i for i, c in enumerate(word, 1) if c == a)
                      for a in "abcd"])


def kempe(adj, seed):
    disk = (1 << len(adj))-2
    seen = {seed}
    queue = [seed]
    for c in queue:
        assert sum(c) == disk and all(x & adj[0] for x in c)
        assert all(not x & adj[i] for x in c for i in vertices(x))
        for i, j in combinations(range(4), 2):
            for part in components(adj, c[i] | c[j]):
                b = list(c)
                b[i] ^= part
                b[j] ^= part
                key = canonical(b)
                if key not in seen:
                    seen.add(key)
                    queue.append(key)
    return seen


def distances(orbit):
    generators = {c[i] | c[j] for c in orbit for i, j in combinations(range(1, 4), 2)}
    dist = {0: 0}
    layer = {0}
    step = 0
    while layer:
        step += 1
        layer = {x ^ y for x in layer for y in generators} - dist.keys()
        dist.update(dict.fromkeys(layer, step))
    assert len(dist).bit_count() == 1
    return dist


def complete(adj, x):
    """Solve y_i+y_j=1 on edges where x_i=x_j by breadth first search."""
    all_bits = (1 << len(adj))-1
    unvisited = all_bits
    y = 0
    free = []
    while unvisited:
        layer = unvisited & -unvisited
        side = x if x & layer else all_bits ^ x
        comp = 0
        parity = 0
        while layer:
            neighbors = 0
            for v in vertices(layer):
                neighbors |= adj[v]
            if neighbors & layer:
                return
            if parity:
                y |= layer
            parity ^= 1
            unvisited ^= layer
            comp |= layer
            layer = neighbors & side & unvisited
        if not comp & 2:
            free.append(comp)
    choices = [all_bits ^ y if y & 2 else y]
    for comp in free:
        choices += [z ^ comp for z in choices]
    yield from choices


def spectrum(n, edges, word):
    adj = graph(n, edges)
    sphere(adj)
    assert len(word) == n-1 and set(word) == set("abcd")
    orbit = kempe(adj, from_word(word))
    dist = distances(orbit)
    cuts = Counter()
    planes = set()
    for t, depth in dist.items():
        for x in [t, t+1]:
            ys = list(complete(adj, x))
            if ys:
                cuts[depth] += 1
            for y in ys:
                assert not (x | y) & 2
                assert all(((x >> i ^ x >> j) | (y >> i ^ y >> j)) & 1
                           for i, j in edges)
                planes.add(tuple(sorted((x, y, x ^ y))))
    types = Counter(tuple(sorted(dist.get(z & ~1, 99) for z in plane))
                    for plane in planes)
    assert min(cuts) == 3 and all(z[0] >= 3 for z in types)
    if n == 87:
        # The three normalized cuts from t1, t11 and t4 in Righi, B.2.
        a, b, c = 0xf3831ac71536c939d0f8c, 0xf3831ac71536c939d178c, 0xaaca726d534596c6ab354
        assert all(dist[t] == 1 for t in (a, b, c))
        assert a ^ b == (1 << 11) | (1 << 12)
        x, y = a ^ b ^ c ^ 1, 0xd387175654744e5b32eb4
        assert dist[x ^ 1] == 3 and tuple(sorted((x, y, x ^ y))) in planes
        assert len(list(complete(adj, x))) == 4 and not list(complete(adj, c ^ 1))
        assert not list(complete(adj, c))
        assert [(x >> i & 1, y >> i & 1) for i in range(6)] == [
            (1, 0), (0, 0), (1, 1), (0, 0), (1, 1), (0, 1)]
        assert not any(success in dist for success in [y & ~1, (x ^ y) & ~1])
    print(n, len(orbit), len(dist).bit_length()-1, 'depths', sorted(cuts.items()),
          'planes', len(planes), sorted(types.items()))
    return orbit, Counter(dist.values()), cuts, types


def disks():
    """Both local replacements. Check all contacts plus the binary lift."""
    for arc in ['VQP', 'Q']:
        sites = 'up' + ('ijk' if len(arc) == 3 else 'i') + 'wmnq'
        outer = 'P' + arc + 'VPVQ'
        rim = list(zip(sites, sites[1:] + 'u'))
        old = rim + [('p', 'q')] + [('y', a) for a in sites[1:]]
        new = rim + list(zip('qABCD', 'ABCDp')) + list(map(tuple, ['uA', 'uD', 'wB', 'wC']))
        for centre, fan in [('T', 'uABCD'), ('L', 'qABwmn'),
                            ('R', sites[1:sites.index('w')+1] + 'CD')]:
            new += [(centre, a) for a in fan]

        def contacts(edges, labels):
            ids = {v: i for i, v in enumerate(labels)}
            adj = graph(len(ids), [sorted((ids[a], ids[b])) for a, b in edges])
            out = set()
            for bit in (0, 1):
                mask = sum(1 << ids[v] for v in labels if labels[v] == bit)
                for comp in components(adj, mask):
                    touch = ''.join(v for v in sites if comp >> ids[v] & 1)
                    assert touch
                    out.add(touch)
            return out

        for u in 'VY':
            c = dict(zip(sites + 'y', u + outer + 'Y', strict=True))
            d = dict(zip(sites + 'ABCDTLR', u + outer + 'PQPQ' +
                         ('V' if u == 'Y' else 'Y') + 'YY', strict=True))
            assert all(c[a] != c[b] for a, b in old)
            assert all(d[a] != d[b] for a, b in new)
            for pair in combinations('PQVY', 2):
                f = {a: int(b in pair) for a, b in c.items()}
                g = {a: int(b in pair) for a, b in d.items()}
                assert g['T'] == f['u'] ^ f['p'] ^ f['q']
                assert contacts(old, f) == contacts(new, g)


def step81(edges, orbit, target_edges, target):
    """Match the first replacement to the separate 87-vertex input."""
    def renumber(i):
        return i - (i > 17)
    step = {tuple(sorted((renumber(i), renumber(j)))) for i, j in edges
            if 17 not in (i, j) and (i, j) != (9, 10)}
    for path in [(9, 80, 81, 82, 83, 10), (80, 15, 83), (81, 30, 82)]:
        step.update(tuple(sorted(e)) for e in zip(path, path[1:]))
    for i, fan in [(84, [15, 80, 81, 82, 83]), (85, [9, 80, 81, 30, 34, 36]),
                   (86, [10, 17, 19, 23, 30, 82, 83])]:
        step.update((j, i) for j in fan)
    assert step == set(target_edges)
    assert {i+j-17 for i, j in edges if 17 in (i, j)} == {10, 18, 20, 24, 31, 35, 37, 9}
    lifted = set()
    for c in orbit:
        col = {v: a for a, mask in enumerate(c) for v in vertices(mask)}
        p, q, v, y, u = [col[i] for i in [10, 9, 31, 17, 15]]
        assert len({p, q, v, y}) == 4 and u in (v, y)
        assert [col[i] for i in (18, 20, 24, 35, 37)] == [v, q, p, p, v]
        t = {renumber(i): a for i, a in col.items() if i != 17}
        t.update(enumerate((p, q, p, q, u ^ v ^ y, y, y), 80))
        lifted.add(canonical([sum(1 << i for i in t if t[i] == a) for a in range(4)]))
    assert lifted == target


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    disks()
    graphs, orbits = {}, {}
    for n, (word, table) in DATA.items():
        edges = [tuple(map(int, e.split('-'))) for e in table.split()]
        orbit, layers, cuts, planes = spectrum(n, edges, word)
        graphs[n], orbits[n] = edges, orbit
        assert len(orbit) == (80 if n == 99 else 20)
        expected = {67: {3: 10, 4: 1, 5: 10}, 99: {3: 34, 5: 31}}
        assert cuts == expected.get(n, {3: 10, 5: 10})
        counts = ([1, 134, 5747, 47599, 122311, 76916, 9196, 240] if n == 99
                  else [1, 35, 485, 3100, 7525, 4658, 565, 15])
        assert layers == dict(enumerate(counts))
        if n == 67:
            assert planes == {(3, 99, 99): 18, (5, 99, 99): 18, (4, 99, 99): 6,
                              (3, 3, 4): 1, (4, 5, 5): 1}
        else:
            m = {99: 80, 137: 50}.get(n, 20)
            assert planes == {(3, 99, 99): m, (5, 99, 99): m}
    step81(graphs[81], orbits[81], graphs[87], orbits[87])
    # Negative and positive controls on K5 and K5 minus 34.
    edges = list(combinations(range(5), 2))
    assert not any(list(complete(graph(5, edges), x)) for x in range(32))
    assert sum(len(list(complete(graph(5, edges[:-1]), x)))
               for x in range(32) if not x & 2) == 6


# Graphs and first seed from righi/kempe-degree-five at tag v2.
# Re-encoded from V, E and the first C record. Vertex 0 is omitted in the seed.
# MIT License
#
# Copyright (c) 2026 Michael Amor Righi
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
DATA = {
    # anc/witness67.txt
    67: ("abacddbabcbcdcdacdcbadbadcadbccbaabdacadacddcbdabcdbabaddcadbcacdb", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-9 1-10 2-3 2-10 2-37 2-38 2-43
2-55 2-60 2-64 3-4 3-64 3-65 3-66 4-5 4-33 4-44 4-46 4-48 4-57 4-66
5-9 5-31 5-33 6-7 6-10 6-11 6-12 6-17 6-34 6-35 7-8 7-12 7-13 7-17
7-18 7-19 8-9 8-13 8-14 8-19 8-25 8-31 9-10 9-14 9-15 9-31 10-11 10-15
10-35 10-37 11-12 11-15 11-16 12-13 12-16 13-14 13-16 14-15 14-16 15-16 17-18 17-20
17-24 17-29 17-34 18-19 18-20 18-21 19-21 19-23 19-25 20-21 20-22 20-24 21-22 21-23
22-23 22-24 22-26 23-25 23-26 23-27 24-26 24-28 24-29 25-27 25-31 25-32 25-33 26-27
26-28 27-28 27-30 27-32 28-29 28-30 29-30 29-34 29-36 29-39 29-40 30-32 30-40 30-41
31-33 32-33 32-41 32-44 32-45 33-44 34-35 34-36 35-36 35-37 36-37 36-38 36-39 37-38
38-39 38-43 39-40 39-42 39-43 40-41 40-42 41-42 41-45 41-47 41-49 42-43 42-49 42-51
42-53 42-54 43-54 43-55 44-45 44-46 45-46 45-47 46-47 46-48 47-48 47-49 47-50 48-50
48-52 48-57 49-50 49-51 50-51 50-52 51-52 51-53 52-53 52-56 52-57 52-58 52-59 53-54
53-56 54-55 54-56 55-56 55-58 55-60 56-58 57-59 57-62 57-66 58-59 58-60 58-61 59-61
59-62 60-61 60-63 60-64 61-62 61-63 62-63 62-65 62-66 63-64 63-65 64-65 65-66
"""),
    # anc/witness81.txt
    81: ("abacddbabcbcdcdaadbbadccabdabcdcdacbdabaccdabdccbadabcbdcdbacbcabddacbcdaadcbcad", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-76 1-80 2-3 2-71 2-72 2-79 2-80
3-4 3-58 3-61 3-62 3-63 3-66 3-71 4-5 4-7 4-8 4-58 5-8 5-48 5-49
5-50 5-53 5-76 6-7 6-10 6-11 6-12 6-19 6-25 6-30 7-8 7-12 7-13 7-30
7-38 7-58 8-9 8-13 8-14 8-48 9-10 9-14 9-15 9-17 9-37 9-42 9-44 9-46
9-48 10-11 10-15 10-17 10-18 10-19 11-12 11-15 11-16 12-13 12-16 13-14 13-16 14-15
14-16 15-16 17-18 17-20 17-24 17-31 17-35 17-37 18-19 18-20 18-21 19-21 19-23 19-25
20-21 20-22 20-24 21-22 21-23 22-23 22-24 22-26 23-25 23-26 23-27 24-26 24-28 24-31
25-27 25-29 25-30 26-27 26-28 27-28 27-29 28-29 28-31 28-32 29-30 29-32 29-33 30-33
30-38 31-32 31-34 31-35 31-36 32-33 32-34 33-34 33-38 33-39 34-36 34-39 34-41 35-36
35-37 35-40 36-40 36-41 36-43 37-40 37-42 38-39 38-57 38-58 38-59 39-41 39-56 39-57
40-42 40-43 41-43 41-45 41-52 41-55 41-56 42-43 42-44 43-44 43-45 44-45 44-46 44-47
45-47 45-51 45-52 46-47 46-48 46-49 47-49 47-50 47-51 48-49 49-50 50-51 50-53 51-52
51-53 51-54 52-54 52-55 53-54 53-74 53-76 54-55 54-73 54-74 54-75 55-56 55-64 55-67
55-69 55-73 56-57 56-60 56-62 56-63 56-64 57-59 57-60 58-59 58-61 59-60 59-61 60-61
60-62 61-62 62-63 63-64 63-65 63-66 64-65 64-67 65-66 65-67 65-68 66-68 66-70 66-71
67-68 67-69 68-69 68-70 69-70 69-72 69-73 70-71 70-72 71-72 72-73 72-78 72-79 73-75
73-78 74-75 74-76 74-77 75-77 75-78 76-77 76-80 77-78 77-79 77-80 78-79 79-80
"""),
    # anc/witness87.txt
    87: ("abacddbabcbcdcdadbbadccabdabcdcdacbdabaccdabdccbadabcbdcdbacbcabddacbcdaadcbcadcbcbaaa", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-75 1-79 2-3 2-70 2-71 2-78 2-79
3-4 3-57 3-60 3-61 3-62 3-65 3-70 4-5 4-7 4-8 4-57 5-8 5-47 5-48
5-49 5-52 5-75 6-7 6-10 6-11 6-12 6-18 6-24 6-29 7-8 7-12 7-13 7-29
7-37 7-57 8-9 8-13 8-14 8-47 9-14 9-15 9-36 9-41 9-43 9-45 9-47 9-80
9-85 10-11 10-15 10-17 10-18 10-83 10-86 11-12 11-15 11-16 12-13 12-16 13-14 13-16
14-15 14-16 15-16 15-80 15-83 15-84 17-18 17-19 17-20 17-86 18-20 18-22 18-24 19-20
19-21 19-23 19-86 20-21 20-22 21-22 21-23 21-25 22-24 22-25 22-26 23-25 23-27 23-30
23-86 24-26 24-28 24-29 25-26 25-27 26-27 26-28 27-28 27-30 27-31 28-29 28-31 28-32
29-32 29-37 30-31 30-33 30-34 30-35 30-81 30-82 30-85 30-86 31-32 31-33 32-33 32-37
32-38 33-35 33-38 33-40 34-35 34-36 34-39 34-85 35-39 35-40 35-42 36-39 36-41 36-85
37-38 37-56 37-57 37-58 38-40 38-55 38-56 39-41 39-42 40-42 40-44 40-51 40-54 40-55
41-42 41-43 42-43 42-44 43-44 43-45 43-46 44-46 44-50 44-51 45-46 45-47 45-48 46-48
46-49 46-50 47-48 48-49 49-50 49-52 50-51 50-52 50-53 51-53 51-54 52-53 52-73 52-75
53-54 53-72 53-73 53-74 54-55 54-63 54-66 54-68 54-72 55-56 55-59 55-61 55-62 55-63
56-58 56-59 57-58 57-60 58-59 58-60 59-60 59-61 60-61 61-62 62-63 62-64 62-65 63-64
63-66 64-65 64-66 64-67 65-67 65-69 65-70 66-67 66-68 67-68 67-69 68-69 68-71 68-72
69-70 69-71 70-71 71-72 71-77 71-78 72-74 72-77 73-74 73-75 73-76 74-76 74-77 75-76
75-79 76-77 76-78 76-79 77-78 78-79 80-81 80-84 80-85 81-82 81-84 81-85 82-83 82-84
82-86 83-84 83-86
"""),
    # notes/lock87/witness99.txt
    99: ("abacddbabcbcdcdaadbbadccabdabcdcdacbdabaccdabdccbadabcbdcdbacbcabddacbcdaadcbcadabcddaacbbcbcdaaad", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-76 1-80 2-3 2-71 2-72 2-79 2-80
3-4 3-58 3-61 3-62 3-63 3-66 3-71 4-5 4-7 4-8 4-58 5-8 5-48 5-49
5-50 5-53 5-76 6-7 6-10 6-11 6-12 6-19 6-25 6-30 7-8 7-12 7-13 7-30
7-38 7-58 8-9 8-13 8-14 8-48 9-14 9-15 9-42 9-44 9-46 9-48 9-81 9-83
9-95 10-11 10-15 10-17 10-18 10-19 10-90 10-96 11-12 11-15 11-16 12-13 12-16 13-14
13-16 14-15 14-16 15-16 15-92 15-95 15-96 17-18 17-20 17-24 17-31 17-35 17-37 17-90
18-19 18-20 18-21 19-21 19-23 19-25 20-21 20-22 20-24 21-22 21-23 22-23 22-24 22-26
23-25 23-26 23-27 24-26 24-28 24-31 25-27 25-29 25-30 26-27 26-28 27-28 27-29 28-29
28-31 28-32 29-30 29-32 29-33 30-33 30-38 31-32 31-34 31-35 31-36 32-33 32-34 33-34
33-38 33-39 34-36 34-39 34-41 35-36 35-37 35-40 36-40 36-41 36-43 37-40 37-42 37-86
37-87 37-89 37-90 38-39 38-57 38-58 38-59 39-41 39-56 39-57 40-42 40-43 41-43 41-45
41-52 41-55 41-56 42-43 42-44 42-81 42-84 42-87 43-44 43-45 44-45 44-46 44-47 45-47
45-51 45-52 46-47 46-48 46-49 47-49 47-50 47-51 48-49 49-50 50-51 50-53 51-52 51-53
51-54 52-54 52-55 53-54 53-74 53-76 54-55 54-73 54-74 54-75 55-56 55-64 55-67 55-69
55-73 56-57 56-60 56-62 56-63 56-64 57-59 57-60 58-59 58-61 59-60 59-61 60-61 60-62
61-62 62-63 63-64 63-65 63-66 64-65 64-67 65-66 65-67 65-68 66-68 66-70 66-71 67-68
67-69 68-69 68-70 69-70 69-72 69-73 70-71 70-72 71-72 72-73 72-78 72-79 73-75 73-78
74-75 74-76 74-77 75-77 75-78 76-77 76-80 77-78 77-79 77-80 78-79 79-80 81-82 81-83
81-84 82-83 82-84 82-88 82-98 83-94 83-95 83-97 83-98 84-87 84-88 85-86 85-89 85-91
85-92 85-93 86-89 86-90 86-91 87-88 87-89 88-89 88-98 89-93 89-97 89-98 90-91 90-96
91-92 91-96 92-93 92-94 92-95 92-96 93-94 93-97 94-95 94-97 97-98
"""),
    # notes/quick_dec15/r4_witness_i6c_137.txt
    137: ("abacdabcdcdcbbbdaaaaadcdcbbdcdccbabdbdcdcdcbabaaababdcdccbdcdaaadcbdcbadcbabbdcbaabadccabaddcadcbdcbaabdcbdcdcbcabadbdcdcdcabaaababbdcdc", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-120 1-125 1-135 1-136 2-3 2-119 2-124
2-134 2-135 3-4 3-118 3-123 3-133 3-134 4-5 4-117 4-122 4-132 4-133 5-121 5-126
5-132 5-136 6-7 6-8 6-9 6-10 6-11 7-8 7-11 7-12 7-16 7-17 8-9 8-15
8-16 8-21 9-10 9-14 9-15 9-20 10-11 10-13 10-14 10-19 11-12 11-13 11-18 12-17
12-18 12-22 12-27 13-18 13-19 13-23 13-28 14-19 14-20 14-24 14-29 15-20 15-21 15-25
15-30 16-17 16-21 16-26 16-31 17-22 17-31 17-37 18-23 18-27 18-38 19-24 19-28 19-39
20-25 20-29 20-40 21-26 21-30 21-41 22-27 22-32 22-37 23-28 23-33 23-38 24-29 24-34
24-39 25-30 25-35 25-40 26-31 26-36 26-41 27-32 27-38 27-48 28-33 28-39 28-49 29-34
29-40 29-50 30-35 30-41 30-51 31-36 31-37 31-47 32-37 32-42 32-48 32-58 32-63 33-38
33-43 33-49 33-59 33-64 34-39 34-44 34-50 34-60 34-65 35-40 35-45 35-51 35-61 35-66
36-41 36-46 36-47 36-57 36-62 37-42 37-47 38-43 38-48 39-44 39-49 40-45 40-50 41-46
41-51 42-47 42-52 42-63 43-48 43-53 43-64 44-49 44-54 44-65 45-50 45-55 45-66 46-51
46-56 46-62 47-52 47-57 48-53 48-58 49-54 49-59 50-55 50-60 51-56 51-61 52-57 52-63
52-73 52-78 53-58 53-64 53-74 53-79 54-59 54-65 54-75 54-80 55-60 55-66 55-76 55-81
56-61 56-62 56-72 56-77 57-62 57-67 57-78 58-63 58-68 58-79 59-64 59-69 59-80 60-65
60-70 60-81 61-66 61-71 61-77 62-67 62-72 63-68 63-73 64-69 64-74 65-70 65-75 66-71
66-76 67-72 67-78 67-82 67-93 68-73 68-79 68-83 68-94 69-74 69-80 69-84 69-95 70-75
70-81 70-85 70-96 71-76 71-77 71-86 71-92 72-77 72-82 73-78 73-83 74-79 74-84 75-80
75-85 76-81 76-86 77-82 77-87 77-92 78-83 78-88 78-93 79-84 79-89 79-94 80-85 80-90
80-95 81-86 81-91 81-96 82-87 82-93 82-103 82-107 83-88 83-94 83-104 83-108 84-89 84-95
84-105 84-109 85-90 85-96 85-106 85-110 86-91 86-92 86-102 86-111 87-92 87-97 87-107 88-93
88-98 88-108 89-94 89-99 89-109 90-95 90-100 90-110 91-96 91-101 91-111 92-97 92-102 93-98
93-103 94-99 94-104 95-100 95-105 96-101 96-106 97-102 97-107 97-112 98-103 98-108 98-113 99-104
99-109 99-114 100-105 100-110 100-115 101-106 101-111 101-116 102-111 102-112 102-117 102-122 103-107 103-113
103-118 103-123 104-108 104-114 104-119 104-124 105-109 105-115 105-120 105-125 106-110 106-116 106-121 106-126
107-112 107-123 107-128 108-113 108-124 108-129 109-114 109-125 109-130 110-115 110-126 110-131 111-116 111-122
111-127 112-117 112-128 113-118 113-129 114-119 114-130 115-120 115-131 116-121 116-127 117-122 117-128 117-133
118-123 118-129 118-134 119-124 119-130 119-135 120-125 120-131 120-136 121-126 121-127 121-132 122-127 122-132
123-128 123-133 124-129 124-134 125-130 125-135 126-131 126-136 127-132 128-133 129-134 130-135 131-136
"""),
    # notes/quick_dec15/r4_witness_i6c_notwin_142.txt
    142: ("abacdabcdcdcbabdaabaacbabddcdcbbdcdcadcaacbabdbabdccbabdadcabbadcaadcdccbabdbabdccbabddcdcbadcaacbabddcbabbdcdcaaabacbdcdadcdcdcbabcbdcdbaaba", """
0-1 0-2 0-3 0-4 0-5 1-2 1-5 1-132 1-136 1-137 2-3 2-135 2-136 2-141
3-4 3-134 3-135 3-140 4-5 4-133 4-134 4-139 5-132 5-133 5-138 6-7 6-8 6-9
6-10 6-11 7-8 7-11 7-12 7-16 7-21 7-26 8-9 8-15 8-16 8-20 8-25 9-10
9-14 9-15 9-19 9-24 10-11 10-13 10-14 10-18 10-23 11-12 11-13 11-17 11-22 12-17
12-26 12-32 13-18 13-22 13-33 14-19 14-23 14-34 15-20 15-24 15-35 16-21 16-25 16-36
17-22 17-27 17-32 18-23 18-28 18-33 19-24 19-29 19-34 20-25 20-30 20-35 21-26 21-31
21-36 22-27 22-33 22-37 23-28 23-34 23-38 24-29 24-35 24-39 25-30 25-36 25-40 26-31
26-32 26-41 27-32 27-37 27-42 28-33 28-38 28-43 29-34 29-39 29-44 30-35 30-40 30-45
31-36 31-41 31-46 32-41 32-42 32-56 33-37 33-43 33-52 34-38 34-44 34-53 35-39 35-45
35-54 36-40 36-46 36-55 37-42 37-47 37-52 38-43 38-48 38-53 39-44 39-49 39-54 40-45
40-50 40-55 41-46 41-51 41-56 42-47 42-56 42-57 42-62 43-48 43-52 43-58 43-63 44-49
44-53 44-59 44-64 45-50 45-54 45-60 45-65 46-51 46-55 46-61 46-66 47-52 47-57 47-68
48-53 48-58 48-69 49-54 49-59 49-70 50-55 50-60 50-71 51-56 51-61 51-67 52-63 52-68
53-64 53-69 54-65 54-70 55-66 55-71 56-62 56-67 57-62 57-68 57-72 57-77 57-82 58-63
58-69 58-73 58-78 58-83 59-64 59-70 59-74 59-79 59-84 60-65 60-71 60-75 60-80 60-85
61-66 61-67 61-76 61-81 61-86 62-67 62-72 63-68 63-73 64-69 64-74 65-70 65-75 66-71
66-76 67-72 67-86 67-87 67-97 68-73 68-82 68-88 68-98 69-74 69-83 69-89 69-99 70-75
70-84 70-90 70-100 71-76 71-85 71-91 71-101 72-77 72-87 73-78 73-88 74-79 74-89 75-80
75-90 76-81 76-91 77-82 77-87 77-92 78-83 78-88 78-93 79-84 79-89 79-94 80-85 80-90
80-95 81-86 81-91 81-96 82-92 82-98 83-93 83-99 84-94 84-100 85-95 85-101 86-96 86-97
87-92 87-97 87-103 87-113 87-118 88-93 88-98 88-104 88-114 88-119 89-94 89-99 89-105 89-115
89-120 90-95 90-100 90-106 90-116 90-121 91-96 91-101 91-102 91-112 91-117 92-98 92-103 93-99
93-104 94-100 94-105 95-101 95-106 96-97 96-102 97-102 97-107 97-118 97-123 98-103 98-108 98-119
98-124 99-104 99-109 99-120 99-125 100-105 100-110 100-121 100-126 101-106 101-111 101-117 101-122 102-107
102-112 103-108 103-113 104-109 104-114 105-110 105-115 106-111 106-116 107-112 107-123 107-132 107-138 108-113
108-124 108-133 108-139 109-114 109-125 109-134 109-140 110-115 110-126 110-135 110-141 111-116 111-122 111-136
111-137 112-117 112-127 112-132 113-118 113-128 113-133 114-119 114-129 114-134 115-120 115-130 115-135 116-121
116-131 116-136 117-122 117-127 118-123 118-128 119-124 119-129 120-125 120-130 121-126 121-131 122-127 122-137
123-128 123-138 124-129 124-139 125-130 125-140 126-131 126-141 127-132 127-137 128-133 128-138 129-134 129-139
130-135 130-140 131-136 131-141 132-137 132-138 133-138 133-139 134-139 134-140 135-140 135-141 136-137 136-141
"""),
}


if __name__ == "__main__":
    check()
