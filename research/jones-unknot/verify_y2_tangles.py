"""Exact checks for the seven-braid family in Y2_TANGLES.md. No external input."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd


def inverse(word):
    return [-a for a in reversed(word)]


def conjugate(word, letter):
    return inverse(word) + [letter] + word


# Bigelow, pp. 403-404. The first half twist here exchanges strands 2,5.
P = [-4, 5, 5, 2, -1, -1]
Q = [4, -5, -2, 1]
A, B = conjugate(P, 3), conjugate(Q, 3)


def permutation(word):
    p = list(range(1, 7))
    for k in word:
        i = abs(k) - 1
        p[i], p[i+1] = p[i+1], p[i]
    return p


def burau(word, t):
    matrix = [[int(i == j) for j in range(6)] for i in range(6)]
    for k in word:
        i = abs(k) - 1
        for row in matrix:
            a, b = row[i:i+2]
            if k > 0:
                row[i:i+2] = [a*(1-t) + b, a*t]
            else:
                row[i:i+2] = [b/t, a + b*(1-1/t)]
    return matrix


# A state pairs top ports 0,...,6 and bottom ports 7,...,13.
IDENTITY = tuple(range(7, 14)) + tuple(range(7))


@cache
def smooth(p, i):
    """Append E_i. Return the new state and whether a circle was detached."""
    a, b = i+6, i+7
    if p[a] == b:
        return p, True
    q = list(p)
    q[a], q[b] = b, a
    q[p[a]], q[p[b]] = p[b], p[a]
    return tuple(q), False


@cache
def circles(p):
    remaining = set(range(14))
    count = 0
    while remaining:
        i = min(remaining)
        while i in remaining:
            remaining.remove(i)
            remaining.remove(p[i])
            i = (p[i]+7) % 14
        count += 1
    return count


def blocks(m, n):
    """Return W and its inverse. Each exponent tuple is numeric or a monomial index."""
    def power(base, k, sign):
        exponent = tuple(sign*x for x in k)
        return conjugate(base, exponent)
    a, ai = power(P, m, 1), power(P, m, -1)
    b, bi = power(Q, n, 1), power(Q, n, -1)
    return a+b+ai+bi, b+a+bi+ai


def jet(word):
    """Return constant and x terms of V/(-r)^w for r=i(1+x), x^2=0."""
    d = {IDENTITY: (1, 0)}
    for k in word:
        i, power = (abs(k), 1 if k > 0 else -1) if isinstance(k, int) else (3, k[0])
        e = defaultdict(lambda: [0, 0])
        for p, (a, b) in d.items():
            q, loop = smooth(p, i)
            e[p][0] += a
            e[p][1] += b
            if loop:
                e[p][1] += 2*power*a
            else:
                # The coefficient at p carries the phase i^(7-circles(p)).
                sign = circles(p) - circles(q)
                assert abs(sign) == 1
                e[q][0] += sign*power*a
                e[q][1] += sign*power*(b+power*a)
        d = {p: v for p, v in e.items() if any(v)}
    u = v = 0
    for p, (a, b) in d.items():
        if circles(p) == 1:
            u -= a
            v -= b
        if circles(p) == 2:
            v += 2*a
    return u, v


def evaluate(word):
    """At r=2, return scaled Jones coefficients in X,Y and positive scale."""
    d = {(IDENTITY, 0, 0): 1}
    scale = 2**6  # clears the denominators at closure
    for k in word:
        if isinstance(k, int):
            i, dx, dy = abs(k), 0, 0
            u, v, factor = (-4, -8, 2) if k > 0 else (-4, -2, 8)
        else:
            i, (dx, dy) = 3, k
            u, v, factor = 5, 2, 5
        scale *= factor
        e = defaultdict(int)
        for (p, a, b), c in d.items():
            q, loop = smooth(p, i)
            z = (-5*(v//2) if loop else v)*c
            e[p, a, b] += u*c
            e[q, a, b] += z
            if dx or dy:
                e[q, a+dx, b+dy] -= z
        d = {key: c for key, c in e.items() if c}
    result = defaultdict(int)
    for (p, a, b), c in d.items():
        k = circles(p)
        result[a, b] += c*(-5)**(k-1)*2**(7-k)
    return result, scale


def valuation(c):
    assert c
    return (c & -c).bit_length()-1


def check_corners(c):
    """Return the four valuations in order --, -+, +-, ++."""
    assert all(abs(i) <= 2 and abs(j) <= 2 for i, j in c)
    g = gcd(*c.values())
    assert g
    d = {key: valuation(v//g) for key, v in c.items() if v}
    corners = tuple(d[key] for key in product((-2, 2), repeat=2))
    if max(corners) <= 1:
        return corners
    assert corners == (4, 0, 4, 0)
    assert min(v for (i, j), v in d.items() if j == -2) == 4
    # n=1 needs a second test after specialization of Y.
    row = [sum(c[i, j] * 16**(j+2) for j in range(-2, 3))
           for i in range(-2, 3)]
    h = gcd(*row)
    assert [valuation(v//h) for v in row] == [0, 2, 1, 2, 0]
    return corners


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    assert permutation(A) == [1, 5, 3, 4, 2, 6]
    assert permutation(B) == [6, 2, 3, 4, 5, 1]
    for i in range(1, len(A+B)+2):
        t = Fraction(i)
        assert burau(A+B, t) == burau(B+A, t)
    bad = conjugate([4, 5, -2, 1], 3)
    assert burau(A+bad, Fraction(2)) != burau(bad+A, Fraction(2))
    # A stabilized positive trefoil. Its polynomial is t + t^3 - t^4.
    c = [1, 1, 1, 2, 3, 4, 5, 6]
    value, scale = evaluate(c)
    assert value == {(0, 0): scale*(4+4**3-4**4)}
    assert jet(c) == (-3, 8)  # divide V by (-r)^8
    for m, n in product(range(-2, 4), repeat=2):
        w, wi = blocks((m,), (2*n,))
        u, v = jet(w + [1, 2, 3, 4, 5, 6] + wi + [-6])
        assert u == 0 and v == 2*(1-48*m*n*(9*m+22*n-5))
    print("Burau identity and controls passed. Checked 36 first-order samples.")
    w, wi = blocks((1, 0), (0, 1))
    counts = Counter()
    for signs in product((-1, 1), repeat=6):
        base = [i*s for i, s in enumerate(signs, 1)]
        coeffs, scale = evaluate(w + base + wi + [-base[-1]])
        coeffs[0, 0] += 5*scale//2
        for i in range(-2, 3):
            assert sum(v for (a, b), v in coeffs.items() if a == i) == 0
            assert sum(v for (a, b), v in coeffs.items() if b == i) == 0
        counts[check_corners(coeffs)] += 1
    print("Primitive corner valuations:", dict(counts))
    assert counts == {(0, 0, 0, 0): 52, (1, 1, 0, 0): 8,
                      (1, 0, 1, 0): 2, (4, 0, 4, 0): 2}


if __name__ == "__main__":
    main()
