#!/usr/bin/env python3
"""Residue elimination for both degree-185 charts, using only rows 0 to 3."""

from math import comb

import verify_total_degree_185 as ref
from verify_total_degree_185 import accum, add, e, gauss


def forcing(U, V, k):
    """Minus the bracket of all previously fixed positive rows."""
    rhs = [{} for _ in range(21)]
    for l in range(1, k):
        for i, ui in U[l].items():
            for j, vj in V[k - l].items():
                coeff = (4 - k + l) * i - (3 - l) * j
                for a, c in ui.items():
                    accum(rhs[i + j - 1], vj, coeff * c, a)
    return rhs


def first_three(A, B):
    U, V = [{j: {ref.ZERO: x} for j, x in A.items()}], [
        {j: {ref.ZERO: x} for j, x in B.items()}
    ]
    for k in range(1, 4):
        rhs = forcing(U, V, k)
        rows = [{9: {e(0, k): C(comb(3, k))}}, {12: {e(0, k): C(comb(4, k))}}]
        if k != 1:
            rows[1][11] = {e(4 if k == 2 else 6): I}
        cols = []
        for side, (limit, partner) in enumerate([(9, B), (12, A)]):
            for j in range(1, limit + 1):
                if side and k == 1 and j == 9:
                    continue
                col = [O] * 21
                for i, x in partner.items():
                    z = 3 * j - (4 - k) * i if side else (3 - k) * i - 4 * j
                    col[i + j - 1] = z * x
                if j in rows[side]:
                    for r, z in zip(rhs, col, strict=True):
                        accum(r, rows[side][j], -z)
                else:
                    cols.append((side, j, col))
        ts = sorted({t for r in rhs for t in r})
        M = [[c[i] for _, _, c in cols] + [r.get(t, O) for t in ts]
             for i, r in enumerate(rhs)]
        assert len(cols) == 18 and len(gauss(M, 18)) == 18
        assert all(z == O for r in M[18:] for z in r)
        for (side, j, _), r in zip(cols, M[:18], strict=True):
            rows[side][j] = {t: z for t, z in zip(ts, r[18:], strict=True) if z != O}
        U.append(rows[0])
        V.append(rows[1])
    return U, V


def moments(A, B, H, d):
    # [w^-1] w^s (H + 4 B d' + B' d) / A, 0 <= s < 8.
    N = [row.copy() for row in H]
    for i, b in B.items():
        for j, dj in d.items():
            accum(N[i + j - 1], dj, (4 * j + i) * b)
    assert not N[0] and A[9] == I
    # Back substitution in A * Laurent = N. Need powers down to -8.
    out = {}
    for power in range(11, -9, -1):
        row = N[power + 9].copy()
        for i in range(1, 9):
            accum(row, out.get(power + 9 - i, {}), -A[i])
        out[power] = row
    assert not out[-1]
    return [out[-s] for s in range(2, 9)]


def test_charts(A, B):
    U, V = first_three(A, B)
    H = forcing(U, V, 4)
    d = {j: {ref.ZERO: (j * A[j + 1])} for j in range(1, 9)}
    assert not any(moments(A, B, [{} for _ in H], d))
    d = {}
    for j in range(1, 9):
        N = 2 * j + 1
        d[j] = {}
        accum(d[j], U[2][j + 1], C(-N), e(3))
        if j + 2 <= 9:
            accum(d[j], U[0][j + 2], C(-comb(N + 1, 2)), e(3, 2))
    eq = moments(A, B, H, d)
    cols = [e(0, 4), add(e(0, 2), e(4)), e(4, 2), add(e(0), e(6)),
            add(e(0, 2), e(3)), add(e(4), e(3)), e(3, 2)]
    assert {t for r in eq for t in r} == set(cols)
    assert len(gauss([[r.get(t, O) for t in cols] for r in eq], 7)) == 7

    # Opposite polynomial chart, using the translation expansion of rows 0..3.
    d = {j: {t: -z for t, z in ref.admission(U, j).items()} for j in range(1, 9)}
    eq = moments(A, B, H, d)
    ac = add(e(1), e(3))
    special = [add(e(1), e(6)), ac, add(e(0), e(6)), add(e(0), e(3))]
    for r in eq:
        assert 2 * r.pop(e(2, 2), O) == r.get(ac, O)
    cols = sorted({t for r in eq for t in r} - set(special))
    assert all(t[3] == t[5] == t[6] == 0 for t in cols)
    M = [[r.get(t, O) for t in special + cols] for r in eq]
    assert gauss(M, 3) == [0, 1, 2]
    assert all(z == O for r in M[3:] for z in r[:4])
    basis = ref.mon(10)
    basis.remove((0, 0, 5, 0))
    products = []
    for r in M[3:]:
        for shift in ref.mon(6):
            row = {add((t[0], t[1], t[2], t[4]), shift): z
                   for t, z in zip(cols, r[4:], strict=True) if z != O}
            assert set(row) <= set(basis)
            products.append([row.get(t, O) for t in basis])
    assert len(products) == 120 and len(basis) == len(gauss(products, 90)) == 90


def verify():
    global O, I, C
    factors = ref.nmod_poly(ref.DATA["poly"], ref.PRIME).factor()[1]
    assert sorted(f.degree() for f, _ in factors) == [1, 1, 4, 4, 13, 59, 166]
    for f, mult in factors:
        assert mult == 1
        C = ref.C = ref.fq_default_ctx(
            modulus=ref.fmpz_mod_poly_ctx(ref.PRIME)([int(c) for c in f.coeffs()]),
            fq_type="FQ_NMOD",
        )
        O = ref.O = C.zero()
        I = ref.I = C.one()
        test_charts(*ref.leading(f))
        print(f.degree(), "first three rows 18, kernel and sum zero, ranks 7, 3, 90")
    print("All 248 classes pass the residue tests.")


if __name__ == "__main__":
    verify()
