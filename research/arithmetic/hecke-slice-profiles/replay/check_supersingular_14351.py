#!/usr/bin/env python3
"""Doubled supersingular divisor at 14351, §12.5 of the Hecke paper.

Python 3.12, standard library. The only operators built here are the
degree 3 and 7 correspondences on supersingular level structures. No
modular-form expansions, eigenvectors, class tables or saved inputs.
"""
from functools import cache
from itertools import product
from math import isqrt

P, Q = 113, 127
NPOINTS = (P + 1) * (Q + 1) // 12
MASK = (1 << NPOINTS) - 1


@cache
def splitting(p):
    return next((a, b) for a, b in product(range(p), repeat=2)
                if (a*a + b*b + 1) % p == 0)


def matrix(v, p):
    """I, i, j, ij with i = (0,1;-1,0) and j = (a,b;b,-a)."""
    x, y, z, t = v
    a, b = splitting(p)
    return x+z*a+t*b, y+z*b-t*a, -y+z*b-t*a, x-z*a-t*b


def columns(v, p):
    a, b, c, d = matrix(v, p)
    assert (a*d - b*c - sum(x*x for x in v)) % p == 0
    return [(a+b*i, c+d*i) for i in range(p)] + [(b, d)]


def action(v, p):
    images = [p if x % p == 0 else (y * pow(x, -1, p)) % p
              for x, y in columns(v, p)]
    assert len(set(images)) == p + 1
    return images


def perm(v):
    left, right = action(v, P), action(v, Q)
    return [x * (Q+1) + y for x in left for y in right]


def orbits():
    """Value at w^i u x is omega^(-i) times the value at representative x."""
    units = [perm(v) for v in [(1, 0, 0, 0), (0, 1, 0, 0),
                               (0, 0, 1, 0), (0, 0, 0, 1)]]
    w = perm((1, 1, 1, 1))  # division by 2 is invisible on lines
    reps, index = [], {}
    for x in range((P+1)*(Q+1)):
        if x in index:
            continue
        for u in units:
            y = u[x]
            for i in range(3):
                assert y not in index
                index[y] = len(reps), (-i) % 3
                y = w[y]
            assert y == u[x]
        reps.append(x)
    assert len(reps) == NPOINTS == 1216
    return reps, index


def neighbours(ell):
    """One integral norm-ell quaternion for each kernel line."""
    found = {}
    bound = isqrt(ell)
    for v in product(range(-bound, bound+1), repeat=4):
        if sum(x*x for x in v) == ell:
            line, = [i for i, (x, y) in enumerate(columns(v, ell))
                     if x % ell == y % ell == 0]
            found.setdefault(line, v)
    assert set(found) == set(range(ell+1))
    return list(found.values())


# A vector over F4 is stored as bits a followed by bits b for a + omega*b,
# with omega^2 = omega + 1. Linear spaces below use binary bases.
def operator(ell, reps, index):
    rows = [0] * NPOINTS
    for v in neighbours(ell):
        image = perm(v)
        for i, x in enumerate(reps):
            j, e = index[image[x]]
            rows[i] ^= (1, 1 << NPOINTS, 1 + (1 << NPOINTS))[e] << j
    return rows


def omega(x):
    a, b = x & MASK, x >> NPOINTS
    return b | ((a ^ b) << NPOINTS)


def apply(rows, x):
    # Constant part of row*x is the binary dot product. For the other
    # part use the constant part of row*(omega*x).
    y = omega(x)
    return sum(((r & x).bit_count() % 2) << j |
               ((r & y).bit_count() % 2) << (j + NPOINTS)
               for j, r in enumerate(rows))


def echelon(rows):
    pivots = {}
    for x in rows:
        while x:
            t = x.bit_length() - 1
            if t not in pivots:
                pivots[t] = x
                break
            x ^= pivots[t]
    return pivots


def kernel(rows, width):
    pivots = echelon(rows)
    out = []
    order = sorted(pivots)
    for j in range(width):
        if j in pivots:
            continue
        x = 1 << j
        for i in order:
            if (pivots[i] & x).bit_count() % 2:
                x |= 1 << i
        out.append(x)
    assert len(out) + len(pivots) == width
    return out


def combine(vectors, x):
    out = 0
    while x:
        bit = x & -x
        out ^= vectors[bit.bit_length()-1]
        x ^= bit
    return out


def compose(A, B):
    return [combine(B, r & MASK) ^ omega(combine(B, r >> NPOINTS)) for r in A]


def cut(space, rows):
    images = [apply(rows, x) for x in space]
    equations = [sum(((v >> j) & 1) << i for i, v in enumerate(images))
                 for j in range(2*NPOINTS)]
    return [combine(space, x) for x in kernel(equations, len(space))]


def times(x, y):
    a, b = x & MASK, x >> NPOINTS
    c, d = y & MASK, y >> NPOINTS
    return ((a & c) ^ (b & d)) | (((a & d) ^ (b & c) ^ (b & d)) << NPOINTS)


def total(x):
    return ((x & MASK).bit_count() % 2) + 2*((x >> NPOINTS).bit_count() % 2)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    reps, index = orbits()
    T = operator(7, reps, index)
    Y = [r ^ (1 << i) for i, r in enumerate(operator(3, reps, index))]
    assert compose(Y, T) == compose(T, Y)
    K = kernel(T + [omega(r) for r in T], 2*NPOINTS)
    assert len(K) == 202
    Y16 = Y
    for _ in range(4):
        Y16 = compose(Y16, Y16)
    V = cut(K, Y16)
    assert len(echelon(V)) == len(V) == 40
    U = []
    for v in V:
        assert apply(T, v) == 0
        x = v
        for i in range(16):
            if i == 13:
                U.append(x)
            x = apply(Y, x)
        assert x == 0
    U = list(echelon(U).values())
    assert len(U) == 6 and len(echelon(V + U)) == len(V)
    print("PASS 14351: 1216 points, F4 dimensions ker(T7), V, Y^13 V = 101, 20, 3")

    # The pair and triple sums control the two polarisations of e_2.
    # Vanishing on basis pairs alone would not test a quadratic expression.
    for x, y in product(U, V):
        r = times(times(x, x), y)
        assert total(r) == 0
        a, b = r & MASK, r >> NPOINTS
        counts = [(a & ~b).bit_count(), (b & ~a).bit_count(), (a & b).bit_count()]
        assert len({c % 4 for c in counts}) == 1
        xy = times(x, y)
        assert all(total(times(xy, z)) == 0 for z in V)
    print("PASS 240 pairs and 9600 triples: all count congruences and polarisations")


if __name__ == "__main__":
    main()
