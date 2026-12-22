"""Localised geometric component groups for discriminant 41*61, level 431.
Run with sage -python check_jl_components.py. The operators on the lower
definite lattices use the dual (function) convention. Only the two
smaller discriminants occur. See HECKE_INTEGRAL_JL.md, (7)-(9).
"""

from collections import defaultdict
from functools import lru_cache, reduce

import numpy as np
from check_scalar_polarisation import MOD, bits, eye, lift, primary, restriction, smith
from sage.all import GF, QQ, ZZ, BrandtModule, diagonal_matrix, matrix, pari


def flags(r, ells):
    p = 431
    ideals = BrandtModule(r).right_ideals()
    d = -int(ideals[0].quaternion_algebra().invariants()[0])
    assert d in (2, 3) and int(ideals[0].quaternion_algebra().invariants()[1]) == -r
    W = diagonal_matrix(ZZ, [1, d, r, d * r])
    A, B = next(
        (x, y) for x in range(p) for y in range(p) if (x * x + d * y * y + r) % p == 0
    )

    @lru_cache(None)
    def action(v):
        s, t, u, w = v
        a, b, c, h = (
            s + A * u - d * B * w,
            -d * t + d * B * u + d * A * w,
            t + B * u + A * w,
            s - A * u + d * B * w,
        )

        def f(i, j):
            x, y = (a * i + b * j) % p, (c * i + h * j) % p
            return x * pow(y, -1, p) % p if y else p

        return np.array([f(i, 1) for i in range(p)] + [f(1, 0)])

    count = len(ideals)
    base = np.arange(count * (p + 1)).reshape((count, p + 1))
    orbit = base.copy()
    shells = defaultdict(list)
    for i, I in enumerate(ideals):
        for j, J in enumerate(ideals):
            U = matrix(QQ, [x.coefficient_tuple() for x in (J * I.conjugate()).basis()])
            gram = (2 * U * W * U.transpose() / (I.norm() * J.norm())).change_ring(ZZ)
            assert gram.det() == r * r
            R = pari(gram).qfminim(2 * max(ells))
            assert R[0] == 2 * R[2].ncols()
            for v in R[2]:
                V = matrix(ZZ, [list(v)])
                h = int((V * gram * V.transpose())[0, 0]) // 2
                if h == 1 or h in ells:
                    x = tuple(int(GF(p)(b)) for b in (V * U)[0])
                    f = action(x)
                    assert len(set(f)) == p + 1
                    shells[i, j, h].append(f)
                    if h == 1:
                        assert i == j
                        orbit[i] = np.minimum(orbit[i], base[i, f])
    assert sum(QQ(1) / len(shells[i, i, 1]) for i in range(count)) == QQ(r - 1) / 12
    piv, orbit = np.unique(orbit, return_inverse=True)
    orbit = orbit.reshape(base.shape)
    m = len(piv)
    print("discriminant", r, "flags", m, flush=True)
    for h in ells:
        width = 1 if h == r else h + 1
        rows = np.empty((m, width), dtype=np.int32)
        for i in range(count):
            cols = []
            for j in range(count):
                maps = shells[i, j, h]
                if not maps:
                    continue
                k = len(shells[j, j, 1])
                arr = np.sort(orbit[j, maps], axis=0)
                assert len(maps) % k == 0 and (arr[::k] == arr[k - 1 :: k]).all()
                cols.extend(arr[::k])
            assert len(cols) == width
            X = np.sort(np.array(cols).T, axis=1)
            rows[orbit[i]] = X
            assert np.array_equal(rows[orbit[i]], X)
        yield h, rows


def run(r, q, expected):
    B = None
    shifts = []
    for h, rows in flags(
        r, list(dict.fromkeys([3, 5, 7, 2, 11, 13, 17, 19, 23, 29, 31, 37, 43, r, q]))
    ):
        bit = int(h in (2, r) or all((x**3 - x - 8) % h for x in range(h)))
        if h == q:
            assert B.shape[1] == {61: 48, 41: 44}[r]
            T = restriction(B, B[rows].sum(axis=1) % MOD)
            S = (q + 1) * eye(len(T))
            smith(np.block([[S, T], [T, S]]), 0, expected)
        if B is None:

            def act(X):
                return (X[rows].sum(axis=1) - bit * X) % MOD

            C = np.zeros((len(rows), len(rows)), dtype=np.int64)
            for i, y in enumerate(rows):
                for j in y:
                    C[i, j] += 1
            masks = bits(C - bit * eye(len(C)))
            B = lift(masks, act, len(primary(masks)))
            assert B.shape[1] == {41: 60, 61: 64}[r]
        elif h == 5:
            D = restriction(B, (B[rows].sum(axis=1) - bit * B) % MOD)
            masks = bits(D)
            B = B @ lift(masks, lambda X: (D @ X) % MOD, len(primary(masks))) % MOD
        shifts.append((rows, bit))
    ds = [
        matrix(
            GF(2),
            (restriction(B, (B[rows].sum(axis=1) - bit * B) % MOD) % 2).astype(
                np.int32
            ),
        )
        for rows, bit in shifts
    ]
    n = B.shape[1]
    result = (
        n - reduce(lambda x, y: x.augment(y), ds).rank(),
        n - reduce(lambda x, y: x.stack(y), ds).rank(),
    )
    print("top and socle", result)
    assert result == (4, 4) and all((D**64).is_zero() for D in ds)


if __name__ == "__main__":
    run(41, 61, {0: 40, 1: 16, 2: 10, 4: 10, 5: 3, 6: 3, 3: 2, 11: 2, 8: 1, 10: 1})
    run(61, 41, {0: 48, 1: 16, 2: 12, 4: 8, 5: 5, 6: 2, 7: 1, 8: 1, 9: 1, 11: 1, 12: 1})
