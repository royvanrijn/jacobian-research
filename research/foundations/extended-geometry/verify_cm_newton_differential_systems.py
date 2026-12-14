"""Exact coefficient-field tests and finite examples. Run with SageMath 10.9.

matrix_test(C, residues) works over an exact field of prime characteristic
including rational function fields. Use all matrices in the same basis
of the polynomial space of weight at most max(w_i). It checks the two
spectral hypotheses, not that any supplied polynomials solve the system.
"""

from itertools import product

from sage.all import GF, PolynomialRing, identity_matrix, matrix, vector


def first_dependence(columns, new):
    """Return coordinates in the independent list, or None."""
    if not columns:
        return [] if new.is_zero() else None
    space = matrix(new.base_ring(), columns).transpose()
    try:
        return list(space.solve_right(new))
    except ValueError:
        return None


def separable_minpoly(C):
    k = C.base_ring()
    U = identity_matrix(k, C.nrows())
    columns = []
    for _ in range(C.nrows() + 1):
        col = vector(k, U.list())
        dep = first_dependence(columns, col)
        if dep is not None:
            f = PolynomialRing(k, "z")([-c for c in dep] + [1])
            return f.gcd(f.derivative()).degree() == 0
        columns.append(col)
        U = C * U
    raise ArithmeticError("Cayley-Hamilton bound exceeded")


def block_part(C, B):
    """Project to ker ad(C) along im ad(C), for semisimple C."""
    if not C * B - B * C:
        return B
    k = C.base_ring()
    n = C.nrows()
    cols = []
    for i in range(n * n):
        unit = matrix(k, n, n)
        unit[i // n, i % n] = 1
        cols.append((C * unit - unit * C).list())
    ad = matrix(k, cols).transpose()
    basis = ad.right_kernel().basis_matrix().transpose()
    image = ad.column_space().basis_matrix().transpose()
    coeff = basis.augment(image).solve_right(vector(k, B.list()))
    return matrix(k, n, n, list(basis * coeff[: basis.ncols()]))


def matrix_test(C, residues):
    """Decide whether C and the list of residues pass tests 1 and 2."""
    k = C.base_ring()
    p = int(k.characteristic())
    n = C.nrows()
    residues = list(residues)
    if not (p > 1 and n > 0 and C.is_square() and k.is_field() and k.is_exact()):
        raise ValueError(
            "Use a nonempty square matrix over an exact positive-characteristic field."
        )
    if any(R.dimensions() != C.dimensions() or R.base_ring() != k for R in residues):
        raise ValueError("Use the same size and field throughout.")
    if not separable_minpoly(C):
        return False
    B = sum(residues, 0 * C)
    blocks = residues + [block_part(C, B)]
    if all((R**n).is_zero() for R in blocks):
        return True
    q = 1
    while q < n:
        q *= p
    powers = [R**q for R in blocks]
    columns = []
    for _ in range(n * len(blocks) + 1):
        col = vector(k, [x for R in powers for x in R.list()])
        dep = first_dependence(columns, col)
        if dep is not None:
            return sum(dep, k.zero()) != k.one()
        columns.append(col)
        powers = [R**p for R in powers]
    raise ArithmeticError("Eigenvalue span bound exceeded")


def chains(x):
    p = int(x.base_ring().characteristic())
    inv = [0] + [pow(i, -1, p) for i in range(1, p)]
    E = [1]
    for v in inv[1:]:
        E.append(E[-1] * v % p)
    return (
        x.parent()(inv),
        x.parent()([v * v % p for v in inv]),
        x.parent()(E),
        x.parent()([a * b % p for a, b in zip(E, inv)]),
    )


def test_log_systems():
    count = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 43):
        k = GF(p)
        x = PolynomialRing(k, "x").gen()
        F = PolynomialRing(k, "y").fraction_field()
        y = F.gen()
        T = matrix(F, 3, 3)
        R = matrix(F, [[0, 0, 0], [-y, 0, 0], [0, 1, 0]])
        S = matrix(F, [[0, 0, 0], [y - 1, 0, 0], [0, 0, 0]])
        assert matrix_test(T, [R, S])
        U, V, Z, E = chains(x)
        assert x * (1 - x) * U.derivative() == x - x**p
        assert x * V.derivative() == U
        assert x * Z.derivative() == x * Z + x**p
        assert x * E.derivative() == Z - 1
        assert Z * Z(-x) + x**p * (E - E(-x)) == 1
        # A quadratic system closed on 1, U, U^2, W.
        W = x.parent()(
            [0] + [0 if j % p == 0 else (U**2)[j] / k(j) for j in range(1, 2 * p)]
        )
        assert x * W.derivative() == U**2
        R = matrix(F, [[0, 0, 0, 0], [-y, 0, 0, 0], [0, -2 * y, 0, 0], [0, 0, 1, 0]])
        S = matrix(
            F, [[0, 0, 0, 0], [y - 1, 0, 0, 0], [0, 2 * (y - 1), 0, 0], [0, 0, 0, 0]]
        )
        assert matrix_test(0 * R, [R, S])
        # Strict sums computed by prefix sums, independent of the differential recursion.
        strict = {(): x.parent().one()}
        for weight in range(1, 5):
            for length in range(1, weight + 1):
                for idx in product(range(1, weight + 1), repeat=length):
                    if sum(idx) != weight:
                        continue
                    a, tail = idx[0], idx[1:]
                    g = strict[tail]
                    coeff = [k.zero()]
                    partial = k.zero()
                    for i in range(1, p):
                        partial += g[i - 1]
                        coeff.append(partial / k(i) ** a)
                    h = strict[idx] = x.parent()(coeff)
                    assert h.valuation() == length
                    if a == 1:
                        assert (1 - x) * h.derivative() == g - x ** (p - 1) * g(1)
                    else:
                        assert x * h.derivative() == strict[(a - 1,) + tail]
                    count += 1
    print("Strict multiple polylogarithms checked:", count)


def test_matrix_criteria():
    for p in (5, 7, 11, 13, 17):
        k = GF(p**2, "w")
        F = PolynomialRing(k, "y").fraction_field()
        y = F.gen()
        w = F(k.gen())
        nil = matrix(F, [[0, 0], [1, 0]])
        assert not matrix_test(nil, [])
        assert not matrix_test(0 * nil, [matrix(F, [[0, 0], [0, -F(1) / 2]])])
        assert matrix_test(matrix(F, [[0]]), [matrix(F, [[y]])])
        assert not matrix_test(
            matrix(F, [[0]]), [matrix(F, [[y]]), matrix(F, [[1 - y]])]
        )
        # A semisimple nonsplit matrix over the rational function field.
        assert matrix_test(matrix(F, [[0, 1], [y, 0]]), [])
        # A semisimple C with nilpotent finite residue but failing block part.
        assert not matrix_test(
            matrix(F, [[0, 0], [0, 1]]), [matrix(F, [[1, 1], [-1, -1]])]
        )
        # The full set of possible constant eigenvalues in a quadratic field.
        for b in k:
            D = matrix(F, [[w, 1], [0, F(b)]])
            assert matrix_test(0 * D, [D]) == (b / k.gen() in GF(p))
        for a, b, passes in [(w, -w, True), (w, w, True), (w, 1 - w, False)]:
            kappa = -(a - 1) * (b - 1)
            R = matrix(F, [[0, 0, 0], [0, 0, 1], [kappa * y, 0, 0]])
            S = matrix(F, [[0, 0, 0], [0, 0, 0], [-kappa * y, -a * b, -a - b]])
            assert matrix_test(0 * R, [R, S]) == passes
        for a, b, passes in [(w, 1, True), (w, 1 + w, True), (w, 2 + w, False)]:
            C = matrix(F, [[0, 0, 0], [0, 0, 0], [0, a, 1]])
            R = matrix(F, [[0, 0, 0], [0, 0, 1], [(1 - a) * y, 0, 1 - b]])
            assert matrix_test(C, [R]) == passes
    print("Spectral tests, including non-split and rejected systems: OK")


def test_quotient():
    p = 8191
    k = GF(p)
    x = PolynomialRing(k, "x").gen()
    _, _, Z, U = chains(x)
    assert Z * Z(-x) + x**p * (U - U(-x)) == 1
    variables = [Z, Z(-x), U, U(-x)]
    terms = (
        [x.parent().one()]
        + variables
        + [v * u for i, v in enumerate(variables) for u in variables[i:]]
    )
    # Rank modulo x^p certifies a lower bound over k(x^p). Equation (11) gives the upper bound.
    assert matrix(k, [[H[i] for i in range(80)] for H in terms]).rank() == 14
    a = 4
    M = 5 * 14
    assert a * M + M * (M - 1) < p

    # A nonzero minor can be found with a subset of the columns.
    def sample_rank(bound):
        rows = []
        for i, j, H in product(range(bound + 1), range(2), terms):
            rows.append(
                [
                    H[(block - j) * p + t - i] if (block - j) * p + t >= i else 0
                    for block in range(4)
                    for t in range(180)
                ]
            )
        return matrix(k, rows).rank()

    h0 = sample_rank(0)
    rank = sample_rank(a)
    assert h0 == 29 and rank == (a + 1) * h0
    print(f"p={p}, monomial rank=14/15, h0={h0}/30, separated rank={rank}/150")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    test_log_systems()
    test_matrix_criteria()
    test_quotient()
