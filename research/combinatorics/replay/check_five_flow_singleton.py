"""Finite checks for FIVE_FLOW_SINGLETON.md. Run with assertions enabled."""
from itertools import combinations, permutations, product


P = ((3, 12), (5, 10), (9, 6))
T = frozenset().union(*P)
EVEN = T | {0, 15}
WORDS = set(range(16))
BITS = (1, 2, 4, 8)


def edge(x, y):
    return frozenset((x, y))


def face(x, y):
    assert (x ^ y).bit_count() == 2
    return {i for i in WORDS if not ((x ^ i) & (15 ^ x ^ y))}


def pair_graphs():
    options = [edge(x, y) for a, b in combinations(P, 2)
               for x, y in product(a, b)]
    tests = []
    for i in (0, 1):
        for other in permutations(P[2]):
            matching = {edge(*pair) for pair in zip(P[i], other)}
            neighbors = [{edge(x, y) for y in P[1-i]}
                         for x in P[i] + P[2]]
            tests.append((matching, neighbors))
    partitions = [frozenset((9, x, y)) for x, y in combinations(T - {9}, 2)]
    for left, right in combinations(partitions, 2):
        corners = [len(left & right), len(left - right)]
        assert sorted(corners) == [1, 2]
    sizes = set()
    for bits in range(1 << len(options)):
        J = [e for i, e in enumerate(options) if bits >> i & 1]
        if any(not m.intersection(J) and any(not n.intersection(J) for n in ns)
               for m, ns in tests):
            continue
        assert len(J) >= 4
        triples = [x | y for x, y in combinations(J, 2) if x & y]
        assert triples
        for group in partitions:
            if all(t in (group, T - group) for t in triples):
                assert all(e <= group or e <= T - group for e in J)
                sizes.add(sum(len(group.intersection(p)) == 1 for p in P))
    assert sizes == {1, 3}
    return 1 << len(options)


def orientations():
    # r is the end whose opposite q has a covered tip.
    q, r = P[2]
    count = 0
    for A, B in permutations(P[:2]):
        for a, b in product(A, B):
            aa, bb = a ^ 15, b ^ 15

            def side(x, y):
                bits = [i for i in BITS if not i & ((x ^ r) | (y ^ r))]
                assert len(bits) == 1
                return {w for w in WORDS if not bits[0] & (w ^ r)}

            X, Y, Z, W = [side(x, y) for x, y in product((a, aa), (b, bb))]
            assert X & Y == face(a, r) and X & Z == face(b, r)
            assert Z & W == face(aa, r)
            assert WORDS - (X | Y) == face(aa, q)
            assert WORDS - (X | Z) == face(bb, q)
            assert WORDS - (Z | W) == face(a, q)
            # All three split, with the two intersections bare.
            active = WORDS - ((X & Y) | (X & Z)) | {a, b, r}
            U = ((Y - {a}) | (Z - {b})) & active
            V = (X - {r}) & active
            assert not U & V and T - (U | V) == {q}
            # P3 stays together. The targets are in two differences at once.
            active = WORDS - ((X & Y) | (Z & W)) | {a, aa, r}
            assert (X & Z & active) - {r} == {b}
            targets = (X ^ Y) & (Z ^ W)
            assert targets == {b, bb, 0, 15}
            assert targets - X in ({bb, 0}, {bb, 15})
            count += 1
    return count


def word_bounds():
    for x, y in combinations(WORDS, 2):
        assert (x ^ y).bit_count() >= (x in EVEN) + (y in EVEN)
    for p, s in product(P[0] + P[1], P[2]):
        t = 15 ^ s
        S, D = face(s, p), face(t, p)
        U = S | face(s, 15 ^ p)
        assert S & face(s, 15 ^ p) == {s}
        assert D & U == {p}
        for label, forced in [(s, D), (t, S)]:
            assert {j for j in WORDS if not (p ^ label) & (p ^ j)} == forced


def counts():
    # A bare face. Rows are triples. Columns are the two test sides.
    row = [(x, y) for x, y in product(range(6), repeat=2)
           if x + y >= 5 and min(16 - 2*x, 16 - 2*y) >= 10]
    matrices = [(u, v) for u, v in product(row, repeat=2)
                if all(11 + 10 - 2*(x+y) > 9 for x, y in zip(u, v))]
    assert matrices == [((2, 3), (3, 2)), ((3, 2), (2, 3))]
    assert 25 - 6 > 9 and 25 - 3 > 10
    assert 30 - 9 == 21 and 9 + 10 - 2*(2+2+2) < 9
    # In the second case any unmarked target of cost four is one pair.
    for k in range(4):
        for d, e in product([0, 4, 6, 8], repeat=2):
            if 11 + 9 + 4*5 + 2*k + d + e <= 44:
                capacity = sum(1 if h == 4 else h for h in (d, e))
                assert capacity < 3-k
    # In the third case the outside receives two exits, both at a tip.
    possible = [(x, y) for x, y in product(range(6), repeat=2)
                if x+y <= 5 and 10-5+2*x >= 11 and 12-5+2*y >= 11]
    assert possible == [(3, 2)]
    assert all(m == 0 and x+y == 2 for m, x, y in product((0, 1), (0, 2), (0, 2))
               if m+x+y == 2)


def eight():
    # Order bounds under the exclusions in Theorem 2.
    for h in range(12, 21, 2):
        if h not in {12, 14, 16, 18}:
            assert h - 9 >= 11
    assert 15 - 3 >= 12 and 20 + 3 - 6 >= 17
    assert 23 - 6 - 5 - 4 == 8
    for degree in (2, 3):
        assert 9 + 3 - 2*degree <= 8

    parts = dict(I='159D', J='89AB', K='4567', L='26AE')
    groups = {k: {int(x, 16) for x in v} for k, v in parts.items()}
    for key, x, y in [('I', 5, 9), ('J', 10, 9), ('K', 5, 6), ('L', 10, 6),
                      ('23AB', 3, 10), ('2367', 3, 6),
                      ('8ACE', 12, 10), ('46CE', 12, 6)]:
        assert {int(s, 16) for s in parts.get(key, key)} == face(x, y)
    for x, y in [('I', 'J'), ('K', 'L')]:
        assert {int(f'{w:04b}'[::-1], 2) for w in groups[x]} == groups[y]
    for i, j in product((3, 12), T - {3, 12}):
        for s in T - {3, 12}:
            if not (i ^ s) & (i ^ j):
                assert {k for k in WORDS if not (i ^ s) & (i ^ k)} == face(i, j)

    def cut_set(word):
        if word.startswith('S'):
            return {x for x in WORDS if x & int(word[1:])}
        return {int(s, 16) for s in parts.get(word, word)}

    rows = [
        ('2E', 'L 5 9 23AB 2367 8ACE 46CE', 'S1 S2 S4 S8 I A 6', 0,
         10+11+11+40, 44+10+5+5),
        ('247E', 'K L 5 9 9 C 6CF 23AB 2367 2367',
         'S1 S2 S2 S4 S4 S8 S8 I 6', 2, 20+5+22+9+10+30, 77+10+5),
        ('247E', 'L 5D 08A 23AB', 'S1 S2 S4 A', 2, 10+11+11+10, 33+5)]
    count = 0
    for omit, lhs, rhs, extra, low, high in rows:
        assert low + extra > high
        for pair in combinations(sorted(WORDS - cut_set(omit)), 2):
            def coefficient(expr):
                return sum(len(set(pair) & cut_set(w)) == 1 for w in expr.split())
            assert coefficient(rhs) - coefficient(lhs) >= extra * (pair == (3, 12))
            count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    word_bounds()
    counts()
    print(f"Checked {eight()} cut coefficients at eight.")
    print(f"Checked {pair_graphs()} pair graphs, {orientations()} orientations,"
          " 120 word pairs and the deletion and attachment bounds.")
