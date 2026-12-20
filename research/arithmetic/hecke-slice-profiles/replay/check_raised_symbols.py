#!/usr/bin/env python3
"""Replay six raised prime-level systems with Sage 10.9.

The residual eigenvalues come from check_raised_primes.py and
check_raised_reciprocity.py. Every shift
is tested for nilpotence and the coefficient bound for saturation.
"""

from check_431_raises_symbols import fast_primary
from check_7223_symbols import Composite
from check_59471_symbols import mul, primary, restrict, shift
from check_squarefree_431 import basis, profile


def check(p, q, inert, test=3):
    M = Composite(p, q)
    start = min(inert)
    T = shift(M.hecke(start))
    selected = fast_primary(T)
    d = {start: restrict(T, selected)}
    dims = [len(M.free), len(selected)]
    for l in dict.fromkeys((3, 5, 7, 2, 11, 13, q, test)):
        if l == start:
            continue
        a = restrict(M.hecke(l), selected)
        if l in inert or l in (2, q):
            a = shift(a)
        sub = primary(a)
        selected = mul(selected, sub)
        d = {j: restrict(b, sub) for j, b in d.items()}
        dims.append(len(selected))
        d[l] = restrict(a, sub)
    ops = list(d.values())

    hilbert = profile(ops, len(selected))
    z = mul(d[test], d[test])
    # Span all operator words of length >=3, including longer words
    # needed to test membership in the cube, not just triples.
    cube = basis(mul(mul(a, b), c) for a in ops for b in ops for c in ops)
    while True:
        more = basis(cube + [mul(a, b) for a in cube for b in ops])
        if len(more) == len(cube):
            break
        cube = more
    assert len(cube) == sum(hilbert[3:])
    survives = len(basis(cube + [z])) > len(cube)
    print(
        p,
        q,
        dims,
        hilbert,
        sum(hilbert),
        "square nonzero",
        any(z),
        "outside cube",
        survives,
        flush=True,
    )

    expected = {
        (1999, 17): ([6001] + [32] * 8, [1, 4, 4, 3, 3, 1]),
        (503, 37): ([3193, 60, 56, 56, 32, 32, 32, 32], [1, 4, 4, 3, 3, 1]),
        (1559, 37): ([9881, 64, 40, 40, 40, 40, 40, 40], [1, 4, 6, 5, 3, 1]),
        (1607, 11): ([3217, 76, 72, 72, 72, 72, 72], [1, 4, 6, 6, 5, 4, 4, 4, 2]),
        (431, 17): ([1297, 88, 88] + [56] * 6, [1, 4, 6, 6, 5, 4, 2]),
        (503, 349): ([29401, 80, 80] + [64] * 5, [1, 4, 6, 6, 5, 4, 4, 2]),
    }
    assert (dims, hilbert) == expected[p, q]
    if (p, q) == (431, 17):
        # T_3 is outside the symbol hypothesis at this prime.
        z3 = mul(d[3], d[3])
        assert any(z3) and len(basis(cube + [z3])) == len(cube)
    assert any(z) == survives == ((p, q) not in ((1999, 17), (503, 37)))


if __name__ == "__main__":
    check(503, 37, {3, 7, 11, 13})
    check(1559, 37, {3, 5, 11, 13})
    check(1607, 11, {3})
    check(1999, 17, {5, 11, 13, 59}, 59)
    check(431, 17, {3, 5, 11, 19}, 19)
    check(503, 349, {3, 7, 11, 13})
