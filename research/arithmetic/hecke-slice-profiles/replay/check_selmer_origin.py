#!/usr/bin/env python3
"""Finite identities for HECKE_SELMER_ORIGIN.md, using integer arithmetic only.

This enumerates binary quadratic polynomials, not arithmetic twist samples.
Python 3.10+ without optimisation. A bit at position x is the value at x.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


def spans(n):
    """Enumerate all subspaces as masks, by adding one vector at a time."""
    spaces = {1: 0}
    todo = [1]
    while todo:
        mask = todo.pop()
        members = [x for x in range(1 << n) if mask >> x & 1]
        for x in range(1, 1 << n):
            if mask >> x & 1:
                continue
            new = mask | sum(1 << (x ^ y) for y in members)
            if new not in spaces:
                todo.append(new)
                spaces[new] = spaces[mask] + 1
    return spaces


def bit(x):
    return x.bit_count() & 1


def forms(n):
    linear = [sum(1 << x for x in range(1 << n) if x >> i & 1)
              for i in range(n)]
    monomials = linear + [u & v for u, v in combinations(linear, 2)]
    values = [0]
    for v in monomials:
        values += [u ^ v for u in values]
    assert len(set(values)) == 1 << (n + comb(n, 2))
    return values


def at(q, x):
    return q >> x & 1


def polar(q, x, y):
    return at(q, x) ^ at(q, y) ^ at(q, x ^ y)


def finite_law(n):
    spaces = sorted(spans(n).items(), key=lambda t: -t[1])
    qs = forms(n)
    counts = Counter()
    zeros = Counter()
    vectors = range(1 << n)
    for q in qs:
        # Count radical vectors directly, then search every candidate subspace.
        size = sum(all(polar(q, x, 1 << i) == 0 for i in range(n)) for x in vectors)
        r = size.bit_length() - 1
        assert size == 1 << r
        d = next(dim for mask, dim in spaces if not q & mask)
        # Sign sum and its dependence on the upper value of d.
        imbalance = (1 << n) - 2*q.bit_count()
        assert (imbalance > 0) == (d == (n+r)//2)
        assert imbalance**2 in (0, 1 << (n+r))
        counts[r, d] += 1
        zeros[r] += (imbalance == 0)
    expected = Counter()
    for r in range(n % 2, n + 1, 2):
        b = (n-r)//2
        mass = prod(1-Fraction(1, 2**j) for j in range(n-r+1, n+1))
        mass *= prod(1-Fraction(1, 2**(2*i-1)) for i in range(1, b+1))
        mass /= 2**comb(r, 2)*prod(1-Fraction(1, 2**i) for i in range(1, r+1))
        plus = Fraction(2**b+1, 2**(b+r+1))
        assert zeros[r] == len(qs)*mass*(1-Fraction(1, 2**r))
        expected[r, b+r] = len(qs)*mass*plus
        expected[r, b+r-1] = len(qs)*mass*(1-plus)
    assert counts == expected
    if n == 2:
        assert counts == {(0, 0): 1, (0, 1): 3, (2, 1): 3, (2, 2): 1}
    print(f"n={n}: {len(qs)} forms, {len(spaces)} subspaces, (R,D)={dict(sorted(counts.items()))}")


def anchor_check(k):
    """Fix the final coordinate to one. Check (2) and the translation of edges."""
    polys = forms(k+1)
    basis = [1 << i for i in range(k)]
    a = 1 << k
    counts = Counter()
    for q in polys:
        ta = at(q, a)
        for u, v in combinations(basis, 2):
            shift = at(q, a ^ u) ^ at(q, u) ^ at(q, a ^ v) ^ at(q, v)
            assert at(q, a ^ u ^ v) == (at(q, u ^ v) ^ ta ^ shift)
            assert polar(q, u, v) == (at(q, a ^ u ^ v) ^ ta ^ at(q, a ^ u) ^ at(q, a ^ v))
        # Values at singletons and pairs determine every remaining bit.
        signature = tuple(at(q, a ^ x) for x in range(a) if x.bit_count() <= 2)
        counts[signature] += 1
    assert len(counts) == 2**(1+k+comb(k, 2))
    assert set(counts.values()) == {2**k}
    print(f"k={k}: {len(counts)} translated tables, {2**k} preimages each")


def orbit_check(d):
    """Test (8), including the signs, for all constraints up to row space."""
    vectors = range(1 << d)
    basis = [1 << i for i in range(d)]
    linear_maps = []
    for cols in product(range(1, 1 << d), repeat=d):
        images = [0]
        for c in cols:
            images += [x ^ c for x in images]
        if len(set(images)) == len(vectors):
            linear_maps.append(images)
    qs = forms(d)
    checked = 0
    for span in spans(d):
        group = [g for g in linear_maps if all(
            bit(w & (g[x] ^ x)) == 0 for w in vectors if span >> w & 1 for x in basis)]
        # For S, XOR the rank-one matrices of the corresponding columns.
        matches = Counter()
        for g in group:
            for s in vectors:
                rows = [0]*d
                for i, x in enumerate(basis):
                    if s & x:
                        for j, y in enumerate(basis):
                            if g[x] & y:
                                rows[j] ^= g[x]
                if all(row in (0, basis[j]) for j, row in enumerate(rows)):
                    t = sum(rows)
                    assert s.bit_count() == t.bit_count()
                    matches[s, t] += 1
        for label in vectors:
            observed = Counter()
            for g in group:
                for q in qs[label::1 << d]:
                    obs = sum(at(q, g[x]) << x for x in vectors)
                    observed[obs] += 1
            lhs = Fraction(len(qs)*sum(v*v for v in observed.values()), sum(observed.values())**2)
            rhs = Fraction(sum((-1)**bit((s ^ t) & label)*v for (s, t), v in matches.items()),
                           len(group))
            assert lhs == rhs
            checked += 1
    print(f"d={d}: {len(linear_maps)} bases, {checked} signed second moments")



def colour_check(n):
    """Check all choices of first bit. Test the polar identity on a basis of forms."""
    vectors = range(1 << n)
    basis = [1 << i for i in range(n)]
    monomials = [x for x in vectors if 1 <= x.bit_count() <= 2]
    choices = 0
    for colours in range(1, 1 << n):
        for pivot in basis:
            if not pivot & colours:
                continue
            directions = {u: u ^ (pivot if u & colours else 0) for u in basis if u != pivot}
            kernel = {0}
            for w in directions.values():
                kernel |= {v ^ w for v in kernel}
            assert kernel == {v for v in vectors if bit(v & colours) == 0}
            for a, wa in directions.items():
                face = {wa}
                for u, w in directions.items():
                    if u != a:
                        face |= {v ^ w for v in face}
                assert face == {v for v in kernel if v & a}
            for monomial in monomials:
                # An ambient extension gives one linear extension of the polar reading.
                q = sum(1 << x for x in vectors if x & monomial == monomial)
                for u, d in directions.items():
                    for x, w in directions.items():
                        assert polar(q, d, w) == (polar(q, d, x) ^
                                                    (bit(x & colours)*polar(q, d, pivot)))
            choices += 1
    print(f"n={n}: {choices} colour and pivot choices, all marked faces and polar identities")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for dimension in range(6):
        finite_law(dimension)
    anchor_check(4)
    orbit_check(3)
    colour_check(5)
