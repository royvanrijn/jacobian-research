"""Cross-check CL2 at the first two centres. CPython 3.12.3, python-flint 0.9.0."""
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_poly

from check_ghost_two import Poly, check, entry, order, v
from check_krw_two import classical, level_two


def kernel(A):
    U, dim = A.numer_denom()[0].nullspace()
    check(dim == 3, "sign dimension")
    return Matrix([row[:dim] for row in U.tolist()])


def identity(m):
    return Matrix([[int(i == j) for j in range(m)] for i in range(m)])


def valuation(A):
    return min(map(order, A.entries()))


def reduce_matrix(A, modulus):
    check(valuation(A) >= 0, "nonintegral matrix")
    return Matrix([[int(x.numerator)*pow(int(x.denominator), -1, modulus) % modulus
                    for x in row] for row in A.tolist()])


def trace(A):
    return sum(int(A[i, i]) for i in range(A.nrows()))


def compare(k, height, residues):
    K, e = divmod(k//2, 2)
    d, m, c = (K-e)//3, K-1, k//2-1
    # The next level-one system in Z_2[X]/Phi_5, with x_2 = X mod 2.
    nxt = classical(k+12288, c, height, 4, residues)
    X = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*5)
    bits = 20
    modulus = 2**bits

    def red(f):
        return fmpz_poly([int(x) % modulus for x in (f % phi).coeffs()])

    beta = X + X**4
    for _ in range(bits//2):
        beta = red(beta**4)
    check(not red(beta**2+beta+1), "Teichmuller root")

    # Move the 4F operator and both odd operators to the 64F basis.
    series = [[entry(i, j, Poly([K, 1]), e)*Q(16)**(j-i)
               for j in range(1, K)] for i in range(1, K)]
    U, derivative = (Matrix([[p[h] for p in row] for row in series]) for h in (0, 1))
    for sign in (1, -1):
        A = U-sign*2**c*identity(m)
        V = kernel(A)
        V = V*Matrix(V.tolist()[d:d+3]).inv()
        W = kernel(A.transpose()).transpose()
        W = (W*V).inv()*W
        check(A*V == Matrix(m, 3) and W*A == Matrix(3, m) and W*V == identity(3),
              "eigenbases")
        check(valuation(V) == 0 and valuation(W) == -1, "lattice")
        # Omitted derivative term as bounded in the note, for K = 15 or 17.
        check(11-c-1+(3*K-1)-c+(2*K+1-5) >= bits, "tail")
        H = -sign*Q(2)**(11-c)*W*derivative*V
        check(reduce_matrix(H, 2) == Matrix([[1, 1, 0], [1, 0, 0], [0, 0, 0]]),
              "signed derivative")
        D = reduce_matrix(H, modulus)
        for _ in range(bits//2):
            D = reduce_matrix(D**4, modulus)
        check(reduce_matrix(D**4-D, modulus) == Matrix(3, 3), "Teichmuller matrix")
        for ell, raw in zip((3, 5), level_two(K, e), strict=True):
            T = Matrix([[raw[i, j]*Q(64)**(j-i) for j in range(m)] for i in range(m)])
            B = W*T*V
            check(T*V == V*B, "restriction")
            B = reduce_matrix(B, modulus)
            # Compare tr(B D(D-other)) / tr(D(D-other)) with the next value.
            for other, depth in ((red(beta**2), 14), (beta, 9+ell-3)):
                den = red(fmpz_poly([trace(D**2)]) - other*trace(D))
                num = red(fmpz_poly([trace(B*D**2)]) - other*trace(B*D))
                check(any(int(x) % 2 for x in den.coeffs()), "projector denominator")
                err = red(num-nxt[ell]*den)
                check(min(map(v, err.coeffs()), default=bits) == depth,
                      "cross comparison", k, sign, ell, depth)
                if depth == 14:
                    shift = pow(ell, k+12288-1, modulus)-pow(ell, k-1, modulus)
                    corrected = red(err+den*shift)
                    check(min(map(v, corrected.coeffs()), default=bits) == 17+ell-3,
                          "weight correction", k, sign, ell)
            print(f"k={k}, U sign {sign:+}, T{ell}: matched 14, "
                  f"weight-corrected {17+ell-3}, swapped {9+ell-3}")


if __name__ == "__main__":
    compare(62, -80, (20, 470))
    compare(68, -110, (28, 382))
