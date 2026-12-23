"""Exact local checks for transfers on Isaacs flower snarks, Python 3.10+.

Bits 0,...,5 index matchings. A state is an ordered triple of pair masks.
The graph is cut at a join. Only the closing identification swaps rails.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from operator import xor
from functools import reduce

FIVE = tuple(a for a in range(32) if a.bit_count() == 2)
SIX = tuple(a for a in range(64) if a.bit_count() == 2)
V = [(a, b, 63 ^ a ^ b) for a, b in product(SIX, repeat=2) if not a & b]
ADJ = {x: [y for y in V if all(not a & b for a, b in zip(x, y))] for x in V}
SPLITS = [i for i in range(32) if i.bit_count() == 3]
BITS = range(8)


def twist(x):
    return x[0], x[2], x[1]


def spokes(x, y):
    return tuple(63 ^ a ^ b for a, b in zip(x, y))


def word_ok(seq):
    return all(y in ADJ[x] for x, y in zip(seq, seq[1:]))


def positive_power(adj, n):
    """Check all starting and ending vertices for paths of exact length n."""
    steps = {x: 1 << i for i, x in enumerate(adj)}
    for _ in range(n):
        steps = {x: reduce(int.__or__, (steps[y] for y in row), 0)
                 for x, row in adj.items()}
    return all(t.bit_count() == len(adj) for t in steps.values())


def norm(adj, n):
    counts = dict.fromkeys(adj, 1)
    for _ in range(n):
        counts = {x: sum(counts[y] for y in row) for x, row in adj.items()}
    return max(counts.values(), default=0)


def bits(x, I):
    """Allowed witness triples, encoded by a set of bits indexed by 0,...,7."""
    return sum(1 << b for b in BITS
               if all((e & I).bit_count() == 1 or ((b >> j) & 1) == int(not e & I)
                      for j, e in enumerate(x)))


@lru_cache(None)
def sums(s, t):
    return sum(1 << b for b in BITS if any((s >> a & 1) and (t >> (a ^ b) & 1)
                                          for a in BITS))


@lru_cache(None)
def split_system(I, p):
    parity = sum(1 << b for b in BITS if b.bit_count() % 2 == p)
    init = {x: bits(x, I) & parity for x in V}
    allowed = {(x, y): bits(spokes(x, y), I) for x in V for y in ADJ[x]}

    def step(x, s, y):
        return sums(s, allowed[x, y]) & init[y]

    return init, step


def automaton(init, step):
    queue = [(x, s) for x, s in init.items() if s]
    seen = set(queue)
    adj = {}
    for x, s in queue:
        row = []
        for y in ADJ[x]:
            t = step(x, s, y)
            if t:
                row.append((y, t))
                if (y, t) not in seen:
                    queue.append((y, t))
                    seen.add((y, t))
        adj[x, s] = row
    return adj


def split_checks():
    assert len(V) == 90 and all(len(row) == 10 for row in ADJ.values())
    assert positive_power(ADJ, 3)
    assert all(sum(3 not in y+spokes(x, y) for y in ADJ[x]) == 6 for x in V if 3 not in x)
    a, b = [automaton(*split_system(7, p)) for p in (0, 1)]
    assert len(a) == 198 and positive_power(a, 4)
    assert len(b) == 126 and norm(b, 10) == 3464593408 < 9**10

    def orbit(x, s):
        if any((v & 7).bit_count() != 1 for v in x):
            assert s.bit_count() == 1
            return 0
        assert s.bit_count() in (1, 4)
        return 1 if s.bit_count() == 4 else 2

    Q = [[6, 0, 4], [6, 4, 0], [2, 4, 0]]
    assert Counter(orbit(*v) for v in a) == {0: 54, 1: 36, 2: 108}
    for v, row in a.items():
        assert Counter(orbit(*u) for u in row) == Counter(dict(enumerate(Q[orbit(*v)])))
    other = automaton(*split_system(11, 0))
    both = {(x, s, t): [(y, u, v) for y, u in a[x, s] for z, v in other[x, t] if y == z]
            for x, s in a for q, t in other if x == q}
    assert len(both) == 414 and norm(both, 5) == 54624 < 9**5

    # Pointwise proof of the two short forbidden patterns.
    for I in SPLITS:
        zero, step = split_system(I, 0)
        one, odd = split_system(I, 1)
        for x in V:
            for y in ADJ[x]:
                rotation = set(x) == set(y)
                u = step(x, zero[x], y)
                assert u
                assert (u != zero[y]) == (zero[x].bit_count() == 1 and zero[y].bit_count() == 4)
                assert u.bit_count() == (1 if u != zero[y] else zero[y].bit_count())
                w = odd(x, one[x], y)
                assert (w == 0) == (rotation and one[x].bit_count() == 1)
                for z in ADJ[y]:
                    v = step(y, u, z)
                    assert not v or v == step(y, zero[y], z)
                    if w:
                        assert odd(y, w, z) == odd(y, one[y], z)
    for x in V:
        for y in ADJ[x]:
            for z in ADJ[y]:
                killed = sum(not step(y, step(x, start[x], y), z)
                             for start, step in (split_system(I, 0) for I in SPLITS))
                assert killed <= 2
                if set(x) == set(y) or set(y) == set(z):
                    assert killed == 0
    print("Split automata 198 and 126 states. Two even splits 414 states.")


def span(rows):
    s = {0}
    for u in rows:
        s |= {t ^ u for t in s}
    return frozenset(s)


def subspaces(dimension):
    # Dual of the even six-bit space, represented with last bit zero.
    return {s: rows for rows in combinations(range(1, 32), dimension)
            if len(s := span(rows)) == 1 << dimension}


def colors(rows):
    return tuple(sum((r >> j & 1) << i for i, r in enumerate(rows)) for j in range(6))


def shape(rows):
    return tuple(sorted(Counter(colors(rows)).values(), reverse=True))


COMMON = {(4, 1, 1), (3, 2, 1)}
RARE = (3, 1, 1, 1)
UNCOMMON = {(2, 2, 1, 1), (2, 2, 2)}
TARGET = (0, 0, 1, 2, 3)


def subspace_checks():
    planes, triples = subspaces(2), subspaces(3)
    assert Counter(map(shape, planes.values())) == {
        (4, 1, 1): 15, (3, 2, 1): 60, (3, 1, 1, 1): 20, (2, 2, 1, 1): 45, (2, 2, 2): 15}
    assert set().union(*(s for s, r in planes.items() if shape(r) in COMMON)) == set(range(32))
    assert len(triples) == 155
    coord = (1, 2, 4, 8, 16, 31)
    expected = {span(t): span((t[0] ^ t[1], t[1] ^ t[2])) for t in combinations(coord, 3)}
    assert len(expected) == len(set(expected.values())) == 20
    for U in triples:
        sub = {s: shape(r) for s, r in planes.items() if s < U}
        assert len(sub) == 7
        if U in expected:
            assert {s: h for s, h in sub.items() if h not in COMMON} == {expected[U]: RARE}
        else:
            assert UNCOMMON.intersection(sub.values())
    return triples


def project(labels, subset):
    return reduce(xor, (v for i, v in enumerate(labels) if subset >> i & 1), 0)


def target_colors(dim):
    # Sort slots, then take the least translate. The two bases are aligned,
    # so we do not divide by GL(dim, 2) on the target alone.
    for w in combinations_with_replacement(range(1 << dim), 5):
        if w[0] or len(span(w)) != 1 << dim:
            continue
        if all(w <= tuple(sorted(v ^ t for v in w)) for t in range(1, 1 << dim)):
            yield w


def invariants(w):
    return [d for d in range(32) if d.bit_count() % 2 == 0 and not project(w, d)]


@lru_cache(None)
def target(w, d):
    edges = [e for e in FIVE]
    labels = {e: project(w, e) for e in edges}
    classes = {}
    for a, b in product(edges, repeat=2):
        c = d ^ a ^ b
        if c in labels:
            classes.setdefault((labels[a], labels[b], labels[c]), set()).add((a, b, c))
    return {k: frozenset(t) for k, t in classes.items()}


def projected(z, w, d):
    by = target(w, d)
    init = {x: by.get(tuple(project(z, e ^ 63) for e in x), frozenset()) for x in V}

    @lru_cache(None)
    def advance(s, t):
        return frozenset(b for b in t if any(all((j ^ k).bit_count() == 2
                                                for j, k in zip(a, b)) for a in s))

    return init, lambda x, s, y: advance(s, init[y])


def synchronized(z, d):
    starts, step = projected(z, TARGET, d)
    init, move = split_system(7, 0)
    # z=000123 has its singleton colours on slots 3,4,5. Reversing the
    # split preserves parity since its distinguishing row has even join sum.
    queue = [(x, starts[x], init[x]) for x in V]
    seen = set(queue)
    for x, s, t in queue:
        assert s and t
        for y in ADJ[x]:
            u, v = step(x, s, y), move(x, t, y)
            assert bool(u) == bool(v)
            if v and (y, u, v) not in seen:
                seen.add((y, u, v))
                queue.append((y, u, v))
    assert len(queue) == (198 if d == 0 else 252)


def rare_planes():
    ws = list(target_colors(2))
    assert len(ws) == 7 and TARGET in ws
    for z in [(0, 0, 1, 1, 2, 3), (0, 0, 1, 1, 2, 2), (0, 0, 0, 1, 2, 3)]:
        sizes, counts = [], []
        for w in ws:
            assert len(invariants(w)) == 4
            for d in invariants(w):
                if z == (0, 0, 0, 1, 2, 3) and w == TARGET and d in (0, 3):
                    synchronized(z, d)
                else:
                    a = automaton(*projected(z, w, d))
                    sizes.append(len(a))
                    counts.append(norm(a, 10))
                    assert counts[-1] <= 9**10
        print("Plane", z, "ordinary tests, largest size and ten-step bound:",
              len(counts), max(sizes), max(counts))


def two_matchings():
    """Close the two projection relations for arbitrary prescribed matchings."""
    choices = [((0, 0, 0, 1, 3), 0), (TARGET, 3)]
    lanes = list(product(range(3), repeat=2))

    def fields(pair):
        i, j = pair
        return tuple(int(k != i) + 2*int(k != j) for k in range(3))

    @lru_cache(None)
    def advance(i, relation, y):
        new = target(*choices[i]).get(fields(y), ())
        return frozenset((a, c) for a, b in relation for c in new
                         if all((e ^ f) in FIVE for e, f in zip(b, c)))

    for root in ((0, 1), (1, 2)):
        end = tuple((0, 2, 1)[i] for i in root)
        ident = tuple(frozenset((b, b) for b in target(w, d)[fields(root)])
                      for w, d in choices)
        queue = [(root, ident, 0, 0)]
        seen = set(queue)
        for x, rels, parity, length in queue:
            if x == end and parity and length == 5:
                assert any(twist(a) == b for rel in rels for a, b in rel)
            for y in lanes:
                if x[0] == y[0] or x[1] == y[1]:
                    continue
                new = tuple(advance(i, rel, y) for i, rel in enumerate(rels))
                state = (y, new, 1-parity, min(5, length+1))
                if state not in seen:
                    seen.add(state)
                    queue.append(state)
        assert len(queue) == 828
    print("Any two distinct matchings: closed both 828-state searches.")


def common_planes():
    z = (0, 0, 0, 1, 1, 2)
    word = [(3, 24, 36), (40, 5, 18), (5, 18, 40), (40, 5, 18), (3, 24, 36)]
    init, move = projected(z, TARGET, 0)
    a = automaton(init, move)
    assert all(init.values()) and len(a) == 162 and all(len(row) == 10 for row in a.values())
    assert word_ok(word) and word[0] == word[-1]
    assert len(init[word[0]]) == 2
    for u in init[word[0]]:
        s = frozenset([u])
        for x, y in zip(word, word[1:]):
            s = move(x, s, y)
        assert s == init[word[-1]]
    for I in SPLITS:
        start, step = split_system(I, 0)
        s = start[word[0]]
        for x, y in zip(word, word[1:]):
            s = step(x, s, y)
        assert s
    print("Type 321: all open walks lift and the four-step return joins both endpoints.")


BARRIER = [(3, 12, 48), (12, 48, 3), (17, 6, 40), (6, 40, 17),
           (9, 18, 36), (20, 40, 3), (34, 17, 12), (20, 10, 33),
           (33, 20, 10), (6, 40, 17), (24, 5, 34), (3, 48, 12)]


def short_words(triples):
    assert word_ok(BARRIER) and BARRIER[-1] == twist(BARRIER[0])
    assert not word_ok([BARRIER[0], BARRIER[0]] + BARRIER[1:])
    labels = {p for x, y in zip(BARRIER, BARRIER[1:]) for p in x + spokes(x, y)}
    assert labels == set(SIX)
    count = 0
    for w in target_colors(3):
        targets = {project(w, b) for b in FIVE}
        assert len(invariants(w)) == 2
        for rows in triples.values():
            z = colors(rows)
            if any(project(z, e ^ 63) not in targets for e in SIX):
                continue
            for d in invariants(w):
                count += 1
                by = target(w, d)
                s = None
                for x in BARRIER:
                    t = by.get(tuple(project(z, e ^ 63) for e in x), ())
                    if s is None:
                        s = t
                    else:
                        s = [b for b in t if any(all(j ^ k in FIVE for j, k in zip(a, b))
                                                for a in s)]
                    if not s:
                        break
                assert not s
    print("Three-dimensional tests:", len(list(target_colors(3))), "target maps,",
          count, "open systems after the label check.")

    # A passing walk. Check the actual witness, including the closing twist.
    good = [BARRIER[0], (20, 33, 10), (40, 6, 17), BARRIER[-1]]
    assert word_ok(good)
    witness = (5, 6, 6, 3)
    init, step = split_system(13, 0)
    for x, y, u, v in zip(good, good[1:], witness, witness[1:]):
        assert init[x] >> u & 1 and step(x, 1 << u, y) >> v & 1
    assert tuple(witness[-1] >> j & 1 for j in range(3)) == twist(
        tuple(witness[0] >> j & 1 for j in range(3)))

    # Direct column test of (m_i+x,m_j+x,m_k+x,D,x) on every allowed input.
    for a in SIX:
        rows = [int(not (a >> i & 1)) for i in (0, 2, 3)]
        for u in (0, 1):
            column = [b ^ u for b in rows] + [sum(rows) % 2, u]
            assert (sum(column) == 2) == ((a & 13).bit_count() == 1 or u == int(not a & 13))
    assert count == 760


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    split_checks()
    triples = subspace_checks()
    two_matchings()
    common_planes()
    rare_planes()
    short_words(triples)


if __name__ == "__main__":
    main()
