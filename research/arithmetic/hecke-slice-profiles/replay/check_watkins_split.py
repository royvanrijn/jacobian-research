#!/usr/bin/env python3
"""Congruence ideals and cotangents at the three elliptic points at 431 times 41 or 61.

Use the signed Manin-symbol lift from check_scalar_polarisation. All matrix
operations in int64 need at most the low 32 bits. No tables of forms, modular
degrees, or conjectural equalities enter the computation.
"""
from math import prod

import numpy as np

from check_59471_symbols import divide, rank
from check_scalar_polarisation import BITS, MOD, Signed, bits, eye, inverse, pivot_rows


def regular_action(ops):
    """Select monomials independent mod 2, up to the rational rank bound."""
    d = len(ops[0])
    rows, words, pivots = [], [], {}

    def add(matrix, word):
        packed = np.packbits((matrix & 1).astype(np.uint8))
        remainder = divide(pivots, int.from_bytes(packed.tobytes(), "little"))[0]
        if remainder:
            rows.append(matrix)
            words.append(word)
            pivots[remainder.bit_length()] = remainder, 0

    add(eye(d), ())
    for i, element in enumerate(rows):
        if 2 * len(rows) == d:
            break
        for j, g in enumerate(ops):
            add(g @ element % MOD, words[i] + (j,))
    n = len(rows)
    assert 2 * n == d
    basis = np.array(rows)
    columns = basis.reshape(n, d*d).T
    piv = pivot_rows(columns)
    left = inverse(columns[piv])
    mats = []
    for g in ops:
        products = (g @ basis % MOD).reshape(n, d*d).T
        T = left @ products[piv] % MOD
        assert not np.any((columns @ T - products) % MOD)
        mats.append(T)
    return words, mats


def quotient(ops, rel, lam, dim):
    """Quotient by a saturated ideal of known rank, preserving the character."""
    n = len(rel)
    idx = pivot_rows(rel.T)
    assert n - len(idx) == dim
    free = sorted(set(range(n)) - set(pivot_rows(rel[:, idx])))
    change = np.column_stack((eye(n)[:, free], rel[:, idx]))
    assert not np.any(lam @ rel % MOD)
    project = inverse(change)[:dim]
    assert not np.any(project @ rel % MOD)
    return [project @ T[:, free] % MOD for T in ops], lam[free]


def kernel(matrix, dim, exponents=None):
    """Smith elimination with known characteristic-zero nullity."""
    A = matrix.copy() % MOD
    n = A.shape[1]
    change = eye(n)
    v = 0
    for i in range(n - dim):
        a = A[i:, i:]
        low = a & -a
        low[low == 0] = MOD
        r, c = np.unravel_index(low.argmin(), a.shape)
        s = int(low[r, c])
        assert (1 << v) <= s < MOD
        v = s.bit_length() - 1
        if exponents is not None and v:
            exponents.append(v)
        a[[0, r]] = a[[r, 0]]
        a[:, [0, c]] = a[:, [c, 0]]
        change[:, [i, i+c]] = change[:, [i+c, i]]
        a[0] = pow(int(a[0, 0]) // s, -1, MOD) * a[0] % MOD
        a[1:] = (a[1:] - np.outer(a[1:, 0] // s, a[0])) % MOD
        coeff = a[0, 1:] // s
        change[:, i+1:] = (change[:, i+1:] - np.outer(change[:, i], coeff)) % MOD
        a[:, 1:] = (a[:, 1:] - np.outer(a[:, 0], coeff)) % MOD
        assert a[0, 0] == s and not np.any(a[0, 1:]) and not np.any(a[1:, 0])
    assert not np.any(A[n-dim:, n-dim:])
    result = change[:, n-dim:]
    assert rank(bits(result)) == dim and not np.any(matrix @ result % MOD)
    return result, BITS - v


def ap(model, p):
    a, b, c, d, e = model
    return p - sum((y*y + a*x*y + c*y - x**3 - b*x*x - d*x - e) % p == 0
                   for x in range(p) for y in range(p))


def valuation(values, precision):
    residues = [int(x) % (1 << precision) for x in values]
    assert any(residues), "valuation not determined"
    return min((x & -x).bit_length() - 1 for x in residues if x)


def shifts(ops, values):
    return [T - a*eye(len(T)) for T, a in zip(ops, values, strict=True)]


def cotangent(operators, lam):
    """Nonunit Smith exponents of J/J^2 from the shifted generators of J."""
    n = len(lam)
    i = int(np.flatnonzero(lam % 2)[0])
    others = [j for j in range(n) if j != i]
    basis = eye(n)[:, others]
    basis[i] = -pow(int(lam[i]), -1, MOD) * lam[others] % MOD
    assert not np.any(lam @ basis % MOD)
    products = np.hstack([T @ basis % MOD for T in operators])
    assert not np.any(lam @ products % MOD)
    exponents = []
    kernel(products[others].T, 0, exponents)
    return tuple(exponents)


def congruence(ops, lam, values):
    n = len(lam)
    assert np.any(lam % 2)
    for T, a in zip(ops, values, strict=True):
        assert not np.any((lam @ T - a*lam) % MOD)
    operators = shifts(ops, values)
    A = np.vstack(operators)
    line, precision = kernel(A, 1)
    return n, n - rank(bits(A)), precision, valuation(lam @ line, precision), cotangent(operators, lam)


def check(q, dims, curves):
    space = Signed(q)
    space.cut(*dims)
    primes = (2, 3, 5, 7, 13, 17, 23, q)
    words, mats = regular_action([space.operator(p) for p in primes])
    n = len(words)
    U = mats[-1]
    delta = (U @ U - eye(n)) % MOD
    K, k = kernel(delta, n - 8)
    assert k == BITS
    for model, expected in curves:
        values = [ap(model, p) for p in primes]
        lam = np.array([prod(values[j] for j in word) for word in words], dtype=np.int64)
        products = np.hstack([T @ K for T in shifts(mats, values)])
        generators = K.shape[1] - rank(bits(products))
        depth = valuation(lam @ K, k)
        assert (generators, depth) == (3, 1)
        full = congruence(mats, lam, values)
        new = congruence(*quotient(mats, delta, lam, n - 8), values)
        signed = congruence(*quotient(mats, U - values[-1]*eye(n), lam, (n - 8)//2), values)
        print(model, "generators", generators, "depth", depth, "full/new/signed", full, new, signed)
        assert [x[1] for x in (full, new, signed)] == [3, 9, 9]
        assert [x[2] for x in (full, new, signed)] == [31, 31, 31]
        assert tuple(x[3] for x in (full, new, signed)) == expected
        assert [sum(x[4]) - x[3] for x in (full, new, signed)] == [4, 4, 4]
        assert [len(x[4]) for x in (full, new, signed)] == [7, 7, 6]
        assert all(max(x[4]) <= 2 for x in (full, new, signed))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert BITS == 32
    # In Z_2[x]/(x(x-4)) at x=0, J^2=4J. Also test a noninitial unit pivot.
    for idx in ([0, 1], [1, 0]):
        op = np.array([[0, 0], [1, 4]], dtype=np.int64)[idx][:, idx]
        assert cotangent([op], np.array([1, 0], dtype=np.int64)[idx]) == (2,)
    check(41, (136, 104), [([1, 1, 0, 8, -37], (4, 3, 2)),
                           ([1, 1, 0, 13, -32], (5, 4, 3))])
    check(61, (144, 112), [([1, 0, 0, 358, -26101], (5, 4, 3))])
