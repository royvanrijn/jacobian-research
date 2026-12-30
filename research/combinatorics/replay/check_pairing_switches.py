"""Exact checks for PAIRING_SWITCHES.md. CPython >= 3.10, no -O."""
from collections import Counter
from itertools import combinations, product

import check_kempe_cuts as disks


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def check_ten():
    windows = [sum(1 << ((i+j) % 10) for j in range(3)) for i in range(10)]
    words = [x for x in range(1024)
             if all((x & w).bit_count() <= 1 for w in windows)]
    edges = {}
    for x, y in combinations(words, 2):
        if not (x & y) and all((x | y) & w for w in windows):
            edges[x, y] = 1 << len(edges)
    faces = [edges[x, y] ^ edges[x, z] ^ edges[y, z]
             for x, y, z in combinations(words, 3)
             if (x, y) in edges and (x, z) in edges and (y, z) in edges]
    rim = [sum(1 << i for i in range(10) if 3*i % 5 == j) for j in range(5)]
    boundary = 0
    for j in range(5):
        boundary ^= edges[tuple(sorted((rim[j-1], rim[j])))]
    data = len(words), len(edges), len(faces), rank(faces), rank(faces+[boundary])
    assert data == (46, 195, 200, 149, 150)
    print("ten-step test", data)


def switched(state, i, j, mask):
    out = list(state)
    out[i] ^= mask
    out[j] ^= mask
    return disks.canonical(out)


def inspect(adj, state):
    rim = [next(x for x in state if x & (2 << i)) for i in range(5)]
    start, = [i for i in range(5) if rim[i] == rim[(i+2) % 5]]
    a, b, _, c, d = rim[start:] + rim[:start]
    assert len({a, b, c, d}) == 4
    contacts = 0
    interior = []
    for i, j in combinations(range(4), 2):
        for part in disks.components(adj, state[i] | state[j]):
            if part & adj[0]:
                contacts += 1
            else:
                interior.append((part, switched(state, i, j, part)))
    assert contacts == 8
    mask, = [m for m in disks.components(adj, a | c) if m & (2 << start)]
    nxt = switched(state, state.index(a), state.index(c), mask)
    return start, 8+len(interior), interior, nxt, (a, b, c, d)


def check_classes():
    for n, (word, table) in disks.DATA.items():
        edges = [tuple(map(int, e.split("-"))) for e in table.split()]
        adj = disks.graph(n, edges)
        disks.sphere(adj)
        states = disks.kempe(adj, disks.from_word(word))
        data = {s: inspect(adj, s) for s in states}
        assert len(data) % 20 == 0
        assert {info[3] for info in data.values()} == states
        counts = Counter()
        for state, (i, j, interior, nxt, _) in data.items():
            counts[i, j % 2] += 1
            assert data[nxt][0] == (i+3) % 5 and (data[nxt][1]-j) % 2
            assert len({t for _, t in interior}) == len(interior)
            for part, t in interior:
                assert data[t][0] == i and (data[t][1]-j) % 2 == 0
                assert (part, state) in data[t][2]
        assert len(counts) == 10 and set(counts.values()) == {len(data)//10}
        lengths = []
        if len(data) == 20:
            x = next(s for s in states if data[s][0:2] == (0, 9))
            order = []
            for _ in range(20):
                order.append(x)
                x = data[x][3]
            assert x == order[0] and set(order) == states
            shared = set()
            for j in range(10):
                x, y = order[2*j:2*j+2]
                i, value, interior, _, (a, b, c, d) = data[x]
                assert i == j % 5 and value == 9 and data[y][1] == 8
                (part, other), = interior
                assert other == order[(2*j+10) % 20]
                aa, bb, cc, dd = data[other][4]
                assert c == cc and d == dd and a ^ aa == b ^ bb == part
                if j < 5:
                    lengths.append(sum(((part >> u) ^ (part >> v)) & 1
                                       for u, v in edges))
                _, b1, c1, _ = data[order[(2*j+2) % 20]][4]
                assert c1 == d and not (b & b1)
                for cut in (b | d, b1 | c1):
                    assert all(col & cut in (0, col) for col in y)
                    shared.add(cut if not cut & 2 else ((1 << n)-2) ^ cut)
            assert len(shared) == 20
        print("order", n, "class", len(data), "J", dict(Counter(
              entry[1] for entry in data.values())), "boundaries", lengths)


def check_heights():
    heights = range(-2, 3)
    identity = {(i, i) for i in heights}
    flip = {(i, -i if abs(i) == 2 else i) for i in heights}
    union = identity | flip
    jump = {(i, j) for i in heights for j in heights if abs(i-j) == 2}
    for r in (identity, flip, union, jump):
        assert any(i == 0 for i, j in r)
        for t, expected in zip((identity, flip, union, jump),
                               (r, {(-i if abs(i) == 2 else i, j)
                                    for i, j in r},
                                jump if r == jump else union,
                                union if r == jump else jump)):
            assert {(i, l) for i, j in r for k, l in t if k == j} == expected
        for sign in (-1, 1):
            pairs = {(i-e, j+sign*e) for i, j in r for e in (-1, 1)
                     if i-e in heights and j+sign*e in heights}
            expected = (jump, flip) if r == jump else (identity, jump)
            assert pairs == expected[sign == 1]


def outputs(x):
    """Enumerate all adjacent rings via their actual vertex colours."""
    rim = [0]
    for letter in x:
        rim.append(rim[-1] ^ letter)
    assert rim[-1] == 0
    lists = [set(range(4)) - {a, b} for a, b in zip(rim, rim[1:])]
    result = set()
    for d in product(*lists):
        y = tuple(a ^ b for a, b in zip(d, d[1:]+d[:1]))
        if 0 not in y:
            result.add(y)
    return result


def exchange_sets(x, starts=()):
    """Disjoint swaps, at most one per cyclic gap of their missing letter."""
    yield starts
    q = len(x)
    for i in range(starts[-1]+2 if starts else 0, q):
        if i == q-1 and starts and starts[0] == 0:
            continue
        t = x[i] ^ x[(i+1) % q]
        if not t:
            continue
        if any((x[j] ^ x[(j+1) % q]) == t and
               (t not in x[j:i] or t not in x[i:]+x[:j]) for j in starts):
            continue
        yield from exchange_sets(x, starts+(i,))


def check_layers():
    words = swaps = 0
    for q in range(5, 9):
        out = {x: outputs(x) for x in product((1, 2, 3), repeat=q)
               if all(x.count(t) % 2 == q % 2 for t in (1, 2, 3))}
        for x, choices in out.items():
            words += 1
            assert choices
            for y in choices:
                assert sorted(y) == sorted(x) and x[1:]+x[:1] in out[y]
            if len(set(x)) != 3:
                continue
            for starts in exchange_sets(x):
                y = list(x)
                for i in starts:
                    j = (i+1) % q
                    y[i], y[j] = y[j], y[i]
                assert choices & out[tuple(y)]
                swaps += 1
    print("closed words", words, "parallel exchange sets", swaps)


def check_sorting():
    # Possible threshold differences, since the total positive and
    # negative parts are each at most 12 by the singleton-sign argument.
    bound = 0
    for row in product(range(-12, 13), repeat=3):
        if min(row) < 0 < max(row) and max(abs(3*r-sum(row)) for r in row) <= 12:
            bound = max(bound, sum(map(abs, row)))
    assert bound == 11
    # Exercise the actual odd-even schedule on all balanced closed
    # pairs through length eight with each letter present.
    pairs = phases = 0
    for q in range(5, 9):
        groups = {}
        for x in product((1, 2, 3), repeat=q):
            totals = tuple(x.count(t) for t in (1, 2, 3))
            if min(totals) == 0 or max(totals)-min(totals) > 2:
                continue
            if any(k % 2 != q % 2 for k in totals):
                continue
            if any(abs(3*x[:p].count(t)-p) > 6 for t in (1, 2, 3)
                   for p in range(q+1)):
                continue
            groups.setdefault(totals, []).append(x)
        for group in groups.values():
            orders = {x: sorted(range(q), key=x.__getitem__) for x in group}
            for x, y in product(group, repeat=2):
                pairs += 1
                keys = [0]*q
                for i, j in zip(orders[x], orders[y]):
                    keys[i] = j
                for phase in range(11):
                    for i in range(phase % 2, q-1, 2):
                        if keys[i] > keys[i+1]:
                            assert y[keys[i]] != y[keys[i+1]]
                            keys[i], keys[i+1] = keys[i+1], keys[i]
                            phases = max(phases, phase+1)
                assert keys == list(range(q))
    print("threshold bound", bound, "pairs", pairs, "maximum phases observed", phases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_ten()
    check_classes()
    check_heights()
    check_layers()
    check_sorting()
