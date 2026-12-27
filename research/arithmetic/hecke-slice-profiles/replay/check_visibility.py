"""Exact controls for HECKE_SIMULTANEOUS_VISIBILITY and HECKE_VISIBILITY_ORDER_FOUR.

Run with Python 3 without -O. No modular symbols or twisted Selmer computation.
"""
from itertools import combinations, product
from math import isqrt


def legendre(x, p):
    value = pow(x, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


def trace(p):
    # Complete the square on [1,-1,1,-9,-8].
    return -sum(legendre((x + 1)**2 + 4*(x**3 - x*x - 9*x - 8), p)
                for x in range(p))


def check_raise(q, b, c, d, z, residue, unit_norm, expected_trace, depth, valuation):
    assert q > 2 and all(q % k for k in range(2, isqrt(q) + 1))
    assert legendre(-431, q) == -1
    # y^3-y-8 = (y+b)(y^2+c*y+d). Check eligibility on the quadratic factor.
    assert all(u % q == 0 for u in (b+c, b*c+d+1, b*d+8))
    assert legendre(c*c - 4*d, q) == -1
    assert (36*d + 78*c + 169) % q == unit_norm and legendre(unit_norm, q) == -1

    def generator(y):
        return z*y*y + 11*y + 1

    # Multiplication by the generator in the power basis, column by column.
    a, e = 1 + z, 11 + 8*z
    assert a*a - 11*e - 8*z*(11*a - e*z) + 88*(11*11 - a*z) == q
    assert generator(-b) % q == 0
    assert ((-12)**3 + 12 - 8) % 431 == (3*12**2 - 1) % 431 == 0
    assert generator(-12) % 431 == residue and legendre(residue, 431) == 1
    roots = (24, 13, 27)
    assert all((y**3-y-8) % 32 == 0 for y in roots)
    assert [(6*y-13) % 8 for y in roots] == [3, 1, 5]
    assert [generator(y) % 8 for y in roots] == [1, 3, 5]
    aq = trace(q)
    assert aq == expected_trace and (q + 1) % (2 << valuation) == 1 << valuation
    assert all((sign*(q+1) - aq) % (2 << depth) == 1 << depth for sign in (-1, 1))
    assert valuation >= depth + 2 and depth >= 3
    print(f"q = {q}, residues 1 3 5, a_q = {aq}, depths {depth} {depth}, v2(q+1) = {valuation}")


def check_prime():
    check_raise(10687, 3333, 7354, 5095, 3, 301, 9111, -104, 3, 6)
    check_raise(1663, 772, 891, 629, -5, 11, 846, 16, 4, 7)
    assert trace(11) == 1
    assert all(legendre(1 - 4*11, p) == -1 for p in (3, 5, 7))
    print("a_11 = 1")


def check_triples():
    # Compute each radical by testing all nonzero vectors against the rows.
    radicals = []
    for a, b, c in product(range(2), repeat=3):
        rows = (2*a + 4*b, a + 4*c, b + 2*c)
        radical = [x for x in range(1, 8)
                   if all((x & row).bit_count() % 2 == 0 for row in rows)]
        if len(radical) == 1:
            radicals.append(radical[0])
        else:
            assert len(radical) == 7 and a == b == c == 0
            radicals.append(0)
    assert sorted(radicals) == list(range(8))
    count = sum(len({0, x, y, z, x ^ y, x ^ z, y ^ z, x ^ y ^ z}) == 8
                for x, y, z in product(radicals, repeat=3))
    assert count == 168
    print("Spanning triples: 168/512 = 21/64")


def check_mixed():
    # Coordinates 0,1,2,3,4 are the elliptic line and the two ordered pairs.
    # A form is the set of unordered coordinate pairs on which it is one.
    zero, four, eight = set(), {(1, 2)}, {(3, 4)}
    omega = four | eight

    def pairing(form, x, y):
        return sum(((x >> i) & (y >> j) & 1) ^ ((x >> j) & (y >> i) & 1)
                   for i, j in form) % 2

    def history(forms):
        space = set(range(32))
        result = []
        for form in forms:
            result.append(space)
            space = {x for x in space if all(not pairing(form, x, y) for y in space)}
        return result + [space]

    base = history([zero, four, eight])
    assert [len(v) for v in base] == [32, 32, 8, 2] and base[-1] == {0, 1}
    spaces = []
    for j, plane, a, b in [(2, four, 1, 2), (3, eight, 3, 4)]:
        common = [zero, four][:j-1] + [plane ^ omega, zero, zero]
        first, diff = {(0, b)}, {(0, a), (0, b)}
        plus, minus = history(common + [first]), history(common + [first ^ diff])
        assert plus[:j] == minus[:j] == base[:j]
        block = {x + (y << a) + (z << b) for x, y, z in product(range(2), repeat=3)}
        assert plus[j:-1] == minus[j:-1] == [block]*3
        assert plus[-1] == {0, 1 << a} and minus[-1] == {0, 1 << b}
        spaces.append(plus[j])

    # The two restrictions of a common form run through all 8 x 8 pairs.
    def restrictions(left, right):
        all_pairs = list(combinations(range(5), 2))

        def on(space):
            return sum(1 << k for k, pair in enumerate(all_pairs)
                       if all((1 << i) in space for i in pair))

        a, b = on(left), on(right)
        return {(mask & a, mask & b) for mask in range(1 << len(all_pairs))}

    assert len(restrictions(*spaces)) == 64
    assert len(restrictions(spaces[0], spaces[0])) == 8
    print("Mixed case: elliptic dimensions 5 5 3 1, four partner lines, 64 restriction pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_prime()
    check_triples()
    check_mixed()
