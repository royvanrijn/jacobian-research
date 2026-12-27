"""Finite cyclotomic checks for OPR7–OPR9. No Mordell–Weil or L-value computation."""

from sage.all import CyclotomicField, QQ, euler_phi, matrix, primitive_root


def check_level(ell, k):
    m = ell**k
    size = int(euler_phi(m))
    field = CyclotomicField(m)
    z = field.gen()
    g = int(primitive_root(m))
    sigma = field.hom([z**g], field)
    theta = sum(z**(ell**i) for i in range(k))

    def orbit_rank(x):
        rows = []
        for _ in range(size):
            rows.append(x.list())
            x = sigma(x)
        return matrix(QQ, rows).rank()

    assert orbit_rank(theta) == size
    assert orbit_rank(theta + theta.conjugate()) == size // 2
    assert orbit_rank(theta - theta.conjugate()) == size // 2
    if k > 1:
        assert orbit_rank(z) < size  # A single primitive root misses lower levels.

    # Solve in the power basis, extending scalars to the character field.
    coeff = CyclotomicField(size)
    root = coeff.gen()
    action = matrix(coeff, [sigma(z**i).list() for i in range(size)])
    conj = matrix(coeff, [(z**(-i)).list() for i in range(size)])
    polys = coeff['T']
    modulus = polys(field.defining_polynomial())
    for a in range(size):
        eigenspace = (action - root**a).left_kernel()
        assert eigenspace.dimension() == 1
        v = eigenspace.basis()[0]
        assert v * conj == (-1)**a * v
        assert polys(list(v)).gcd(modulus) == 1

    # Multiplicity on the two copies of each permutation module in (2).
    # Each cyclic coset action contributes one factor X^length - 1.
    cycles = [int(euler_phi(ell**i)) for i in range(1, k+1)] * 2
    ring = QQ['X']
    X = ring.gen()
    poly = ring.one()
    for length in cycles:
        poly *= X**length - 1
    assert poly.degree() == 2*(m-1)
    for a in range(size):
        level = next(j for j in range(1, k+1)
                     if a % ell**(k-j) == 0)
        factor = (root**a).minpoly()
        assert poly.valuation(ring(factor)) == 2*(k-level+1)
        # Compare the determinant obstruction with the subgroup of level-one twists.
        assert ((2*(m-1)*a) % size == 0) == (level == 1)


if __name__ == "__main__":
    for params in ((3, 1), (3, 2), (3, 3), (5, 1), (5, 2), (7, 1)):
        check_level(*params)
        print("ell=%d k=%d: orbit ranks, character units, multiplicities and determinants pass" % params)
