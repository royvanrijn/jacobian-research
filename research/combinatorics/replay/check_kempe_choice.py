"""Prescribing a transfer. CPython 3.12, standard library, run without -O."""
from collections import Counter
from itertools import combinations, permutations

import check_kempe_cuts as cuts
from check_kempe_adjacent import normalized, valid


# Vertices 0,...,5 of the patch lie on its boundary. Row i is the
# adjacency mask of vertex i. This includes the six boundary edges.
PATCH = (67618, 2245, 1610, 50196, 1081384, 1245201, 902,
         6466, 12992, 9540, 25100, 69763, 993664, 546560,
         566280, 1851416, 137249, 1380384, 1740800, 323584, 426032)


def disks(copies, replacements):
    edges = set()
    for path, offset in copies:
        copy = dict(enumerate(path, 1))
        copy.update((i, i + offset) for i in range(6, 87))
        for edge in cuts.DATA[87][1].split():
            i, j = map(int, edge.split('-'))
            if i:
                edges.add(tuple(sorted((copy[i], copy[j]))))
    for boundary, start in replacements:
        copy = boundary + list(range(start, start + 15))
        for i, j in combinations([0, 2, 4], 2):
            edges.remove(tuple(sorted((copy[i], copy[j]))))
        for i, mask in enumerate(PATCH):
            for j in cuts.vertices(mask):
                assert PATCH[j] >> i & 1
                edges.add(tuple(sorted((copy[i], copy[j]))))
    return edges


def check_sphere(adj):
    n = len(adj)
    assert min(map(int.bit_count, adj)) == 5
    assert len(list(cuts.components(adj, (1 << n) - 1))) == 1
    assert sum(a.bit_count() for a in adj) == 6*n - 12
    for a in adj:
        assert len(list(cuts.components(adj, a))) == 1
        assert all((a & adj[i]).bit_count() == 2 for i in cuts.vertices(a))
    # In a sphere triangulation with all triangles facial, every
    # induced 4-cycle must be excluded and an induced 5-cycle
    # must be the whole link of some vertex.
    links = set(adj)

    def walk(path, mask):
        i = path[0]
        if len(path) >= 3 and adj[path[-1]] >> i & 1:
            if len(path) >= 4:
                assert len(path) == 5 and mask in links
            return
        if len(path) < 5:
            for j in cuts.vertices(adj[path[-1]] & ~mask):
                if j > i and not any(adj[j] >> k & 1 for k in path[1:-1]):
                    walk(path + [j], mask | (1 << j))

    for i in range(n):
        walk([i], 1 << i)


def colours(word):
    return tuple(sum(1 << i for i, letter in enumerate(word) if int(letter) == c)
                 for c in range(4))


def switch(state, i, j, component):
    y = list(state)
    y[i] ^= component
    y[j] ^= component
    return tuple(y)


def available(adj, state, v):
    return {i for i, part in enumerate(state) if not adj[v] & part}


def closed(adj, seed, v, w=None):
    missing = (1 << v) | ((1 << w) if w is not None else 0)
    queue = [cuts.canonical(seed)]
    seen = set(queue)
    transfers = 0
    for state in queue:
        valid(adj, state, missing)
        left = available(adj, state, v)
        if w is None:
            assert not left
        else:
            right = available(adj, state, w)
            assert all(i == j for i in left for j in right)
            transfers += bool(left & right)
        for i, j in combinations(range(4), 2):
            for part in cuts.components(adj, state[i] | state[j]):
                y = cuts.canonical(switch(state, i, j, part))
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
    return seen, transfers


def contractions(adj, full):
    # Find witnesses. A failed trial is never used to assert nonexistence.
    edges = [(i, j) for i, mask in enumerate(adj) for j in cuts.vertices(mask) if i < j]
    original = [next(j for j, p in enumerate(full) if p >> i & 1) for i in range(len(adj))]

    def attempt(a, b, order):
        # Give b the colour of a. Repair conflicts away from a,b.
        parts = list(full)
        c = original[a]
        parts[original[b]] ^= 1 << b
        parts[c] |= 1 << b
        trials = 0

        def extend(todo, fixed):
            nonlocal trials
            trials += 1
            if trials >= 5000:
                return False
            if not todo:
                return True
            bit = todo & -todo
            i = bit.bit_length() - 1
            old = original[i]
            for new in order:
                touch = adj[i] & parts[new]
                if touch & fixed:
                    continue
                parts[new] |= bit
                parts[old] ^= bit
                if extend((todo ^ bit) | touch, fixed | bit):
                    return True
                parts[old] |= bit
                parts[new] ^= bit
            return False

        if extend((adj[b] & parts[c]) ^ (1 << a), (1 << a) | (1 << b)):
            return parts
        return None

    for u, v in edges:
        result = next(y for a, b in ((u, v), (v, u)) for order in permutations(range(4))
                      if (y := attempt(a, b, order)) is not None)
        assert sum(p.bit_count() for p in result) == len(adj)
        word = [next(j for j, p in enumerate(result) if p >> i & 1) for i in range(len(adj))]
        assert [(a, b) for a, b in edges if word[a] == word[b]] == [(u, v)]
    print('verified contractions', len(edges))


def double(heptagon):
    copies = [([6, 0, 1, 2, 3], 1), ([6, 3, 4, 5, 0], 82)]
    patches = [([3, 53, 76, 80, 6, 161], 169), ([0, 134, 157, 161, 6, 80], 184)]
    if heptagon:
        patches.append(([4, 147, 152, 153, 3, 199], 200))
    edges = disks(copies, patches)
    rim = [0, 1, 2, 3, 199, 4, 5] if heptagon else [0, 1, 2, 3, 4, 5]
    v = 215 if heptagon else 199
    w = v + 1
    edges.update((i, v) for i in rim[:4])
    edges.update((i, w) for i in rim[3:] + [0, v])
    adj = cuts.graph(w + 1, edges)
    check_sphere(adj)
    assert adj[v].bit_count() == 5 and adj[w].bit_count() == 5 + heptagon
    word = (
        '012121323021301302032102113023001231201031103201323032102302130310'
        '223103233201032121233330320212013322031002312130320132120031230123'
        '132013031201021332010233210132020231113231010303032103230101313132'
        '0'
    )
    if heptagon:
        word += "0213130201013132"
    assert len(word) == v
    assert ''.join(word[i] for i in rim) == ('0121021' if heptagon else '012121')
    seed = colours(word)
    assert available(adj, seed, v) == available(adj, seed, w) == {3}
    seen, transfers = closed(adj, seed, v, w)
    factor = 1 + heptagon
    assert len(seen) == 288*factor and transfers == 96
    counts = Counter(normalized(tuple(next(c for c, p in enumerate(x) if p >> i & 1)
                                      for i in rim)) for x in seen)
    assert Counter(counts.values()) == {16: 14*factor, 32: 2*factor}

    changes = {74: 0, 76: 3, 169: 0, 172: 1, 173: 0, 176: 3, 177: 1}
    mask = sum(1 << i for i in rim)
    altered = list(map(int, word))
    for i, c in changes.items():
        assert altered[i] != c and not (adj[i] | (1 << i)) & mask
        altered[i] = c
    state = colours(altered)
    missing = (1 << v) | (1 << w)
    valid(adj, state, missing)

    def contacts(x):
        return [sorted(p & mask for p in cuts.components(adj, x[i] | x[j]))
                for i, j in combinations(range(4), 2)]

    assert contacts(seed) == contacts(state)
    # Use fixed names throughout the two switches.
    for i, j, vertex, size in [(0, 1, 0, 56), (0, 3, 1, 40)]:
        part, = [p for p in cuts.components(adj, state[i] | state[j]) if p >> vertex & 1]
        assert part.bit_count() == size
        state = switch(state, i, j, part)
        valid(adj, state, missing)
    assert available(adj, state, v) == {0} and available(adj, state, w) == {3}
    full = list(state)
    full[0] |= 1 << v
    full[3] |= 1 << w
    valid(adj, full, 0)
    contractions(adj, full)
    print(len(adj), 'closed', len(seen), 'transfers', transfers, 'repair in two')


def two_spokes():
    copies = [([7, 0, 1, 2, 3], 3), ([8, 3, 4, 5, 6], 84), ([7, 3, 8, 6, 0], 165)]
    patches = [([3, 55, 78, 82, 7, 244], 252), ([6, 136, 159, 163, 8, 222], 267),
               ([0, 217, 240, 244, 7, 82], 282), ([8, 230, 235, 236, 3, 163], 297)]
    edges = disks(copies, patches)
    edges.add((0, 6))
    edges.update((i, 312) for i in (0, 1, 2, 3))
    edges.update((i, 313) for i in (3, 4, 5, 6))
    edges.update((i, 314) for i in (0, 312, 3, 313, 6))
    adj = cuts.graph(315, edges)
    check_sphere(adj)
    assert [adj[i].bit_count() for i in (0, 312, 3, 313, 6)] == [15, 5, 21, 5, 14]
    bad = (
        '32313010201021232301022103112032301021302321103201320302130103213'
        '12300213120023130212123332123030302123312001321302023012313002132'
        '00321230120213010312230103223010230303111030232121030223013320121'
        '03023102123301203120102310301231321002313200213102323211110201313'
        '030302112321010202323130203131010102321010323131010202')
    good = (
        '32313013230211023031320123311203212100223213302130023200120112301'
        '31203103123201310202301320321132132003312001132021312032031102302'
        '13023201301132012131201302032213030230132120102032312310210230230'
        '10123023013023002210122302102031031320121320113020232100321303201'
        '013132232101302012123303132120120313001320021201013202')
    assert len(bad) == len(good) == 314
    assert bad[:7] + bad[-2:] == good[:7] + good[-2:] == '323130102'
    v = 314
    seed = colours(bad)
    assert len(closed(adj, seed, v)[0]) == 320
    valid(adj, colours(good), 1 << v)
    for w in (312, 313):
        other = 625 - w
        for word in (bad, good):
            state = tuple(p & ~(1 << w) for p in colours(word))
            valid(adj, state, (1 << v) | (1 << w))
            assert int(word[w]) in available(adj, state, v) & available(adj, state, w)
            if word == bad:
                seen, transfers = closed(adj, state, v, w)
                assert len(seen) == 1152 and transfers == 384
            else:
                part, = [p for p in cuts.components(adj, state[0] | state[2])
                         if p >> other & 1]
                full = list(switch(state, 0, 2, part))
                full[int(word[w])] |= 1 << w
                full[int(word[other])] |= 1 << v
                valid(adj, full, 0)
    contractions(adj, full)
    print(len(adj), 'trapped', 320, 'both closed', 1152, 'transfers', 384)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    double(False)
    double(True)
    two_spokes()
