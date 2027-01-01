"""Finite controls for MINOR_HEIGHTS.md and THETA_INTERVALS.md. Run with sage -python."""
from itertools import combinations, permutations, product

from sage.all import ZZ, prime_range

from check_pfaffian_coefficients import counts


def pairing_bits():
    fixed = (13, 137, 181, 269)
    assert all(ZZ(a).is_prime(proof=True) and a % 4 == 1 and
               ZZ(a).kronecker(431) == -1 for a in fixed)
    eligible = [int(q) for q in prime_range(4097)
                if q % 4 == 3 and q.kronecker(431) == -1]
    pairs = {3*a*b for a, b in combinations(fixed, 2)}
    v = counts(pairs | {13*q for q in eligible})
    assert len(v) == 147 and all(v[n] % 4 == 0 for n in pairs)
    assert all(v[13*q] % 2 == 0 for q in eligible)
    sample = [q for q in eligible if v[13*q] % 4 == 2]
    edges = list(combinations(fixed[1:], 2))
    w = counts({13*a*b*q for a, b in edges for q in sample})
    assert len(w) == 207 and all(c % 8 == 0 for c in w.values())
    words = [sum((w[13*a*b*q] // 8 % 2) << j for j, (a, b) in enumerate(edges))
             for q in sample]
    for cutoff, expected in [(1024, [2, 3, 1, 6, 3, 0, 3, 3]),
                             (2048, [5, 5, 3, 6, 5, 0, 6, 7]),
                             (4096, [10, 9, 5, 9, 10, 7, 10, 9])]:
        block = [word for q, word in zip(sample, words) if q <= cutoff]
        assert [block.count(i) for i in range(8)] == expected
        print(cutoff, len(block), expected)
    first = [sample[words.index(i)] for i in range(8)]
    assert first == [43, 251, 331, 107, 31, 2111, 67, 83]
    print("first witnesses", first)


def induced_group():
    # Coordinates are (residual action, old cocycle, character, lift).
    # All permutations of the three nonzero vectors are linear.
    vectors = range(4)
    identity = tuple(vectors)
    group = list(product([(0, *p) for p in permutations((1, 2, 3))],
                         vectors, range(2), vectors))

    def mul(g, h):
        s, x, c, u = g
        t, y, d, w = h
        return tuple(s[i] for i in t), x ^ s[y], c ^ d, u ^ s[w] ^ (c*s[y])

    unit = (identity, 0, 0, 0)
    inv = {g: next(h for h in group if mul(g, h) == unit) for g in group}
    stabilizer = [g for g in group if g[1] == 0 and g[0][1] == 1]
    assert len(group) == 192 and len(stabilizer) == 16
    for g, h in product(stabilizer, repeat=2):
        assert (mul(g, h)[3] >> 1) == ((g[3] ^ h[3]) >> 1)
    inertia = (identity, 0, 1, 0)
    for x in vectors:
        h = (identity, x, 0, 0)
        assert mul(mul(inertia, h), mul(inv[inertia], inv[h])) == (identity, 0, 0, x)

    def test(g):
        s, x, c, u = g
        fixed = [v for v in (1, 2, 3) if s[v] == v]
        lifts = [p for p in vectors if s[p] ^ p == x]
        if len(fixed) != 1 or not lifts:
            return None
        # The Weil pairing is one on distinct nonzero vectors.
        values = {int((u ^ (c*s[p])) not in (0, fixed[0])) for p in lifts}
        assert len(values) == 1
        return values.pop()

    for c in (0, 1):
        good = [g for g in group if g[2] == c and test(g) is not None]
        assert len(good) == 24 and sum(map(test, good)) == 12
        for g in good:
            orbit = {mul(mul(h, g), inv[h]) for h in group}
            assert {test(a) for a in orbit} == {test(g)}
            assert {a[3] >> 1 for a in orbit if a in stabilizer} == {test(g)}
    print("192 lift states, 24 eligible per character value, 12 ones each")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    induced_group()
    pairing_bits()
