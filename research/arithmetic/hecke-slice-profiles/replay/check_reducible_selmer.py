"""Small binary witnesses for the two reducible Selmer proofs. No number-field input."""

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


if __name__ == "__main__":
    check_colours()
    check_blocks()
    print("16 colours, both minus-one blocks, and quadratic-field tests passed")
    check_higher()
