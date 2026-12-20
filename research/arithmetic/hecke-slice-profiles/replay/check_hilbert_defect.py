"""Integral product at norm 40289. Run with sage -python, SageMath 10.9.

Theorem 7.12 supplies the rank-six integral block and its mod-2 basis.
Lift its row space directly from the 672-orbit Brandt matrices. The
calculation modulo four suffices. Repeat modulo 16 with a different cut
and verify all 25 products before extracting the same divided operator.
"""
from itertools import product

from sage.all import GF, QQ, ZZ, Integers, identity_matrix, matrix

from check_hilbert_40289 import Action, eigenvalue


def lift(shifts, precision, cut):
    """Solve for the rank-six summand as a common left kernel."""
    k = GF(2)
    R = Integers(2**precision)
    D = [d.change_ring(R) for d in shifts]
    # Each shift squares to zero modulo two on the selected lattice.
    # Hence its 2*precision power kills that lattice at this precision.
    H = D[cut[0]] ** (2 * precision)
    for i in cut[1:]:
        H = H.augment(D[i] ** (2 * precision))
    h = H.change_ring(k)
    cols = h.pivots()
    assert len(cols) == 666
    W = H.matrix_from_columns(cols)
    B = h.left_kernel_matrix()
    piv = B.pivots()
    free = [i for i in range(672) if i not in piv]
    assert B.matrix_from_columns(piv) == identity_matrix(k, 6)
    inverse = W.change_ring(k).matrix_from_rows(free).inverse()
    # Fix the six identity columns, correct the other columns one bit at a time.
    L = B.change_ring(ZZ)
    for j in range(1, precision):
        err = (L.change_ring(R) * W).change_ring(ZZ)
        assert not err % (2**j)
        bit = (err / (2**j)).change_ring(ZZ).change_ring(k) * inverse
        L[:, free] += 2**j * bit.change_ring(ZZ)
    L = L.change_ring(R)
    assert L * H == 0 and L.matrix_from_columns(piv) == identity_matrix(R, 6)
    S = [(L * d).matrix_from_columns(piv) for d in D]
    assert all(a * L == L * d for a, d in zip(S, D))
    return S


def products(S):
    k, R = GF(2), S[0].base_ring()
    basis = matrix(R, [a.list() for a in [identity_matrix(R, 6)] + S])
    cols = basis.change_ring(k).pivots()
    assert len(cols) == 6
    inv = basis.matrix_from_columns(cols).change_ring(ZZ).change_ring(QQ).inverse()
    inv = inv.change_ring(R)
    rows = []
    for i, j in product(range(5), repeat=2):
        v = matrix(R, 1, (S[i] * S[j]).list())
        row = v.matrix_from_columns(cols) * inv
        assert row * basis == v and row[0, 0] == 0
        rows.append(row.list()[1:])
    table = matrix(ZZ, rows)
    assert not table % 2
    return table


def check_spectrum(shifts, f):
    """Check the divided polynomial on a larger lattice, using column vectors."""
    # The first cut of Theorem 7.12 has dimension seven. It includes
    # the constant eigenfunction, split off by the fourth operator.
    R = Integers(128)
    U, V = [a.change_ring(R) for a in shifts[:2]]
    assert U * V == V * U
    # U^2 is even on both summands. Work modulo 2^7 so the degree-six
    # polynomial can be rescaled by 2^6 and then reduced modulo two.
    D = U**14
    k = GF(2)
    cols = D.change_ring(k).pivots()
    assert len(cols) == 665
    rows = D.matrix_from_columns(cols).change_ring(k).transpose().pivots()
    A = D.matrix_from_rows_and_columns(rows, cols)
    B = A.change_ring(k).inverse().change_ring(R)
    for _ in range(3):
        B = 2 * B - B * (A * B)
    assert B * A == identity_matrix(R, 665)
    extras = [i for i in range(D.ncols()) if i not in cols]
    W = matrix(R, 672, 7)
    W[extras, :] = identity_matrix(R, 7)
    W[list(cols), :] = -B * D.matrix_from_rows_and_columns(rows, extras)
    assert D * W == 0
    P = V * W
    Y = P.matrix_from_rows(extras)
    assert W * Y == P
    # V acts on constants by (1 + 5) - 2 = 4. Remove this factor
    # before rescaling. The augmentation of the curve gives the zero root.
    full = Y.change_ring(ZZ).charpoly()
    t = full.parent().gen()
    g, rem = full.quo_rem(t - 4)
    assert not rem[0] % 128
    coeffs = [g[i] % 128 for i in range(7)]
    assert all(not coeffs[i] % 2**(6 - i) for i in range(7))
    scaled = f.parent()([coeffs[i] // 2**(6 - i) for i in range(7)])
    assert scaled == f.parent().gen() * f
    print("PASS scaled spectrum on the seven-dimensional cut:", scaled.factor())


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    action = Action(40289, 3448)
    assert len(action.reps) == 672
    primes = [(2, 0), (2, 1), (3, 0), (4, -1), (7, 0)]
    values = [eigenvalue(t) for t in primes]
    assert values == [-1, 2, -4, 3, -5]
    shifts = [matrix(ZZ, action.T(t)) - e for t, e in zip(primes, values)]
    first = products(lift(shifts, 2, [0, 3]))
    second = products(lift(shifts, 4, [3, 1, 0]))
    assert second % 4 == first
    # Row i gives (T_(2+w) - 2) times the i-th basis element of J, divided by 2.
    M = (first[5:10] / 2).change_ring(ZZ).change_ring(GF(2))
    masks = [sum(int(v) << j for j, v in enumerate(row)) for row in M]
    assert masks == [18, 4, 5, 9, 10]
    f = M.charpoly()
    x = f.parent().gen()
    assert f == (x + 1) * (x**4 + x**3 + 1)
    assert (x**4 + x**3 + 1).is_irreducible()
    print("PASS norm 40289, lifts mod 4 and 16, product rows", masks)
    print("Divided multiplication:", f.factor())
    check_spectrum(shifts, f)


if __name__ == "__main__":
    main()
