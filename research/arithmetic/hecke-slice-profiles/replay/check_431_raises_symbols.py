#!/usr/bin/env python3
"""Replay the two held-out raises of 431 on complete relative symbols.

Run sage -python check_431_raises_symbols.py with Sage 10.9.
The saturation check in profile uses the coefficient-pairing bound.
"""

from check_7223_symbols import Composite
from check_59471_symbols import mul, primary, restrict, shift
from check_squarefree_431 import basis, profile
from sage.all import GF, matrix


def fast_primary(T):
    """Find the generalised kernel on row vectors by preimages.

    Eliminate [T | 1]. The first rows give preimages of an echelon
    basis of the image, the last rows give the kernel. A row is in
    the image iff its coordinates at the pivots reconstruct it.
    """
    n = len(T)
    L = matrix(GF(2), n, 2 * n)
    for i, c in enumerate(T):
        L[i, i + n] = 1
        while c:
            j = c.bit_length() - 1
            L[i, j] = 1
            c ^= 1 << j
    L.echelonize()

    piv = [j for j in L.pivots() if j < n]
    rank = len(piv)
    assert len(L.pivots()) == n
    pre = L[:rank, n:]
    img = L[:rank, :n]
    K = L[rank:, n:]
    B = K
    while True:
        coeff = B.matrix_from_columns(piv)
        span = (B + coeff * img).left_kernel().basis_matrix()
        C = K.stack((span * coeff) * pre)
        if C.nrows() == B.nrows():
            break
        assert C.nrows() > B.nrows()
        B = C
    return [int("".join(map(str, z.list()))[::-1], 2) for z in B]


def check(q):
    M = Composite(431, q)
    T = shift(M.hecke(3))
    selected = fast_primary(T)
    d = {3: restrict(T, selected)}
    dims = [len(M.free), len(selected)]
    for l in (5, 7, 2, 11, q):
        a = restrict(M.hecke(l), selected)
        if l != 7:
            a = shift(a)
        if l == 5:
            sub = primary(a)
            selected = mul(selected, sub)
            d = {j: restrict(b, sub) for j, b in d.items()}
            dims.append(len(selected))
            a = restrict(a, sub)
        d[l] = a
    ops = list(d.values())
    hilbert = profile(ops, len(selected))
    z = mul(d[3], d[3])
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
    assert dims == {181: [13105, 88, 32], 373: [26929, 72, 40]}[q]
    assert sum(hilbert) == {181: 16, 373: 20}[q]
    assert any(z) == survives == (q == 373)


if __name__ == "__main__":
    for q in (181, 373):
        check(q)
