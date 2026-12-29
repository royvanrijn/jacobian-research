"""Weight 4158 from the entire classical Fourier matrix, without BC1.

CPython 3.12.3, python-flint 0.9.0. All row and column indices in the
divisibility and determinant tests are one-based.
"""

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


D = 346
LENGTH = 2*D+1
MODULUS = 1 << (8*D)
MASK = fmpz(MODULUS-1)
RING = fmpz_mod_poly_ctx(MODULUS)


def eisenstein(m, c):
    sigma = [0]*LENGTH
    for i in range(1, LENGTH):
        for j in range(i, LENGTH, i):
            sigma[j] += i**m
    return RING([1]+[c*x for x in sigma[1:]])


def matrix():
    e4 = eisenstein(3, 240)
    e6 = eisenstein(5, -504)
    product = [1]+[0]*(LENGTH-1)
    for i in range(1, LENGTH):
        for j in range(LENGTH-1, i-1, -1):
            product[j] -= product[j-i]
    delta = RING([0, 1])*RING(product).pow_trunc(24, LENGTH-1)
    quotient = delta.mul_low(e4.inverse_series_trunc(LENGTH).pow_trunc(3, LENGTH), LENGTH)
    form = e4.pow_trunc(1038, LENGTH).mul_low(e6, LENGTH)
    columns = []
    for _ in range(D):
        form = form.mul_low(quotient, LENGTH)
        columns.append([fmpz(int(form[i])) for i in range(LENGTH)])
    basis = [[col[i] for col in columns] for i in range(1, D+1)]
    # The second term of T_2 vanishes modulo 2^2768.
    even = [[col[2*i] for col in columns] for i in range(1, D+1)]
    require(all(row[i] == 1 and not any(row[i+1:]) for i, row in enumerate(basis)),
            "basis is not unit lower triangular")

    def solve(l, r, rhs):
        if r-l == 1:
            return rhs
        mid = (l+r)//2
        upper = solve(l, mid, rhs[:mid-l])
        block = fmpz_mat([row[l:mid] for row in basis[mid:r]])
        rest = fmpz_mat(rhs[mid-l:])-block*fmpz_mat(upper)
        return upper+solve(mid, r, [[x & MASK for x in row] for row in rest.tolist()])

    result = solve(0, D, even)
    error = fmpz_mat(basis)*fmpz_mat(result)-fmpz_mat(even)
    require(all((x & MASK) == 0 for x in error.entries()), "full Fourier action")
    return result


def check_rows(rows):
    for i, row in enumerate(rows, 1):
        for j, entry in enumerate(row, 1):
            require(entry % (1 << max(0, 8*i-4*j-1)) == 0, ("row cost", i, j))


def main():
    rows = matrix()
    check_rows(rows)
    n = 14
    # A size-m principal minor using an index > n after slope normalization.
    require(min(2*m*m-33*m+4*(n+1) for m in range(1, D+1)) == -76,
            "omitted minor bound")
    square = fmpz_mat([row[:n] for row in rows[:n]])
    coeffs = square.charpoly().coeffs()[::-1]
    require(len(coeffs) == n+1 and all(coeffs), "leading square")
    heights = [(int(x) & -int(x)).bit_length()-1-30*i for i, x in enumerate(coeffs)]
    require(heights == [0, -24, -48, -64, -80, -80, -79, -79, -79, -80,
                        -80, -63, -46, -21, 4], "normalized heights")
    require(30*n+max(heights) < 8*D, "precision")
    rows[-1][0] += 1
    try:
        check_rows(rows)
    except ArithmeticError as exc:
        require(exc.args == (("row cost", D, 1),), "wrong corruption detected")
    else:
        raise ArithmeticError("damaged tail accepted")
    print("4158: 346 Fourier columns and row bounds passed, damaged tail rejected")
    print("Normalized minimum -80 at 4,5,9,10. Every omitted minor costs at least -76.")


if __name__ == "__main__":
    main()
