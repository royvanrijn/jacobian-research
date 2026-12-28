"""Small binary witnesses for the reducible Selmer proofs. No number-field input."""

from itertools import permutations, product

# A plane vector is x + 2*y. A matrix is the ordered pair of its columns.
I, N, P = (1, 2), (0, 1), (0, 2)
ZERO = (0, 0)
ALL = list(product(range(4), repeat=2))
UNITS = list(permutations((1, 2, 3), 2))


def add(a, b):
    return a[0] ^ b[0], a[1] ^ b[1]


def act(a, v):
    return (a[0] if v & 1 else 0) ^ (a[1] if v & 2 else 0)


def mul(a, b):
    return act(a, b[0]), act(a, b[1])


def trace(a):
    return (a[0] & 1) ^ (a[1] >> 1)


def nullity(a):
    return sum(act(a, v) == 0 for v in range(4)).bit_length() - 1


def check_colours():
    u = add(I, N)
    assert {s for s in UNITS if mul(s, u) == mul(u, s)} == {I, u}
    nil = [a for a in ALL if a != ZERO and mul(a, a) == ZERO]
    assert len(nil) == 3
    assert {tuple(mul(mul(s, a), mul(s, s) if mul(s, s) != I else s)
                  for a in nil) for s in UNITS} == set(permutations(nil))
    for a in ALL:
        c = a[0] >> 1
        delta = add(I if c else ZERO, N if c ^ trace(a) else ZERO)
        assert mul(mul(u, a), u) == add(a, delta)
        for b in ALL:
            if trace(a) != trace(b):
                continue
            conjugate = any(mul(s, a) == mul(b, s) for s in UNITS)
            readings = (nullity(a), nullity(add(a, I)))
            assert conjugate == (readings == (nullity(b), nullity(add(b, I))))
    assert mul(mul(P, N), add(P, I)) == ZERO
    assert mul(mul(add(P, I), N), P) == N


def counts(colours, rows, edges=()):
    """Enumerate all vectors directly, in prime order, including zero."""
    n = len(colours)
    t = list(map(trace, colours))
    assert len(rows) == n and all(len(row) == n for row in rows)
    for i, j in product(range(n), repeat=2):
        if i != j:
            assert (rows[i][j] != rows[j][i]) == bool(t[i] * t[j])
    size = balanced = 0
    for v in product(range(4), repeat=n):
        values = [act(a, x) for a, x in zip(colours, v)]
        for i, j in product(range(n), repeat=2):
            if rows[i][j] == "1":
                values[i] ^= v[j]
        for i, j in edges:
            values[i-1] ^= act(N, v[j-1])
            values[j-1] ^= act(N, v[i-1])
        if not any(values):
            size += 1
            total = 0
            for bit, x in zip(t, v):
                if bit:
                    total ^= x
            balanced += total == 0
    assert size == 1 << (size.bit_length() - 1)
    assert balanced == 1 << (balanced.bit_length() - 1)
    return size.bit_length() - 1, balanced.bit_length() - 1


def check_blocks():
    for colours, rows in [
        ([P, P, N], ["101", "101", "110"]),
        ([P, P, P, add(P, N)], ["1001", "1100", "1100", "0110"]),
    ]:
        other = [add(a, I) if trace(a) else a for a in colours]
        assert counts(colours, rows) == (2, 2)
        assert counts(other, rows) == (1, 1)
    for d, z in product(range(2), repeat=2):
        diff = add(I if d else ZERO, N if z else ZERO)
        a = add(P, diff)
        got = counts([a]*4, ["0000", "1100", "1100", "1111"], [(2, 4), (3, 4)])
        assert got == ((2, 1) if d else (4, 3))
        b = add(a, (2, 0))
        assert counts([b]*2, ["00", "11"]) == ((0, 0) if z else (2, 1))
    # Even quadratic-field tests, including the ambiguity of an upper
    # versus a lower nonzero nilpotent in the one-vertex test.
    for c, cp, d, z in product(range(2), repeat=4):
        a = (2*c, 0)
        b = (d + 2*cp, z + 2*d)
        same = (counts([a], ["0"]) == counts([b], ["0"]) and
                counts([a]*2, ["00", "00"], [(1, 2)]) ==
                counts([b]*2, ["00", "00"], [(1, 2)]))
        assert same == (c == cp and d == z and d <= c)


def star(a):
    return add(a, I) if trace(a) else a


def pair(x, y):
    return ((x & 1) * (y >> 1)) ^ ((x >> 1) * (y & 1))


def span(vectors):
    values = {0}
    for v in vectors:
        values |= {v ^ w for w in values}
    return values


def check_higher():
    # Test the obstruction equations on all matrix units and all vectors.
    for a, t, x, y in product(ALL, ALL, range(4), range(4)):
        comm = add(mul(a, t), mul(t, a))
        assert not trace(comm) and mul(star(t), comm) == mul(comm, t)
        assert pair(act(comm, x), y) == (
            pair(act(a, act(t, x)), y) ^ pair(act(a, x), act(star(t), y)))
    # Every binary subalgebra needed at the last rank comparison.
    algebras = {frozenset(ALL), frozenset([ZERO, I])}
    for a in ALL:
        algebras.add(frozenset([ZERO, I, a, add(I, a)]))
    assert len(algebras) == 9
    for algebra in algebras:
        # On two independent copies each of the four entries between
        # columns can be toggled. Test the entire span of (7).
        entries = list(product(algebra, repeat=2))
        bits = [sum(pair(act(r, i), act(s, j)) << k
                    for k, (r, s) in enumerate(entries))
                for i, j in product((1, 2), repeat=2)]
        blocks = span(bits)
        assert len(blocks) == len(algebra)
        for block in blocks:
            row = {s: (block >> entries.index((I, s))) & 1 for s in algebra}
            assert all((block >> k) & 1 == row[mul(star(r), s)]
                       for k, (r, s) in enumerate(entries))
    # Extra-space Schur argument in the first nonempty hyperbolic plane.
    for cross in product(range(4), repeat=2):
        for half in (1, 2):
            assert not pair(cross[0] & half, cross[1] & half)
    print("4096 commutator identities, all 9 algebras and 16 cross matrices passed")


def check_plane_pairs():
    """Enumerate pair algebras with a common plane and matching invertibility."""
    allowed = {(a, b) for a, b in product(ALL, repeat=2)
               if (a in UNITS) == (b in UNITS)}

    def enlarge(space, letter):
        # Linear closure on adjoining a letter, then adjoin any missing product.
        while True:
            space = space | frozenset((add(a, letter[0]), add(b, letter[1]))
                                      for a, b in space)
            if not space <= allowed:
                return None
            products = {(mul(a, c), mul(b, d))
                        for (a, b), (c, d) in product(space, repeat=2)}
            if products <= space:
                return space
            letter = next(iter(products - space))

    def line_test(space, side):
        for p in space:
            j = p[side]
            if p[1-side] != ZERO or j == ZERO or mul(j, j) != ZERO:
                continue
            v, = [x for x in range(1, 4) if not act(j, x)]
            if all(act(a[side], v) in (0, v) and act(star(a[side]), v) in (0, v)
                   for a in space):
                return True
        return False

    seen = {frozenset((b, b) for b in (ZERO, I, a, add(I, a)))
            for a in ALL if a not in (ZERO, I)}
    assert len(seen) == 7
    todo = list(seen)
    exceptional = 0
    while todo:
        space = todo.pop()
        if not any(all(mul(s, a) == mul(b, s) for a, b in space) for s in UNITS):
            assert line_test(space, 0) or line_test(space, 1)
            exceptional += 1
        for letter in allowed - space:
            larger = enlarge(space, letter)
            if larger and larger not in seen:
                seen.add(larger)
                todo.append(larger)
    assert exceptional
    print(f"{len(seen)} pair algebras with matching invertibility, "
          f"{exceptional} requiring the invariant-line test")


def check_last_rank():
    """Two independent pairs in L + L, dim L = 4, with disjoint supports."""
    # Interleave the two coordinates at each of the four primes.
    def local(bits):
        rows = [0] * 4
        for bit, (i, j) in enumerate((i, j) for i in range(4) for j in range(i)):
            if bits >> bit & 1:
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
        return rows

    def translate(rows, s):
        return [row ^ sum(1 << (2*j + 1 - i % 2) for j in range(4)
                          if s[i//2] >> j & 1) for i, row in enumerate(rows)]

    def rank(rows):
        return len(span(rows)).bit_length() - 1

    # x1 = (e1,e2), x2 = (e3,e4). For the extra rank-two form use
    # ell = e1^* + e4^*, which sends these to the two target basis vectors.
    outer = [9, 0, 0, 9]
    for a, b in product(range(64), repeat=2):
        rows = local(a) + [v << 4 for v in local(b)]
        s = []
        for i in (0, 4):
            row = rows[i] ^ rows[i+3]
            for parity in (1, 0):
                s.append(sum(((row >> (2*j+parity)) & 1) << j for j in range(4)))
        assert all((s[i] >> j ^ s[j] >> i) & 1 == 0
                   for i, j in product(range(4), repeat=2))
        old = translate(rows, s)
        assert old[0] == old[3] and old[4] == old[7]
        assert rank(translate(old, outer)) == rank(old) + 2
    print("4096 alternating block pairs passed the last rank change")


if __name__ == "__main__":
    check_colours()
    check_blocks()
    print("16 colours, both minus-one blocks, and quadratic-field tests passed")
    check_higher()
    check_plane_pairs()
    check_last_rank()
