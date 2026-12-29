"""Finite exact controls for M16–M20. CPython 3.12 and python-flint 0.9.0."""

from math import comb, factorial, prod

from flint import fmpq as Q, fmpq_mat as RMat, fmpz_mat as Mat

from check_maeda_projectors import LATTICES, certify, forms, gram, hecke, require, valuation


def v(x):
    return valuation(x.numerator)-valuation(x.denominator) if x else float("inf")


def g(n):
    return v(factorial(3*n))-v(factorial(n))-1


def b(n):
    return n-1+v(factorial(n))


def poch(x, r, step=1):
    return prod(x+step*i for i in range(r))


def choose(x, r):
    if r < 0:
        return 0
    return comb(x, r) if x >= 0 else (-1)**r*comb(r-x-1, r)


def mat(n, m, entry):
    return RMat([[entry(i, j) for j in range(1, m+1)] for i in range(1, n+1)])


def factors(K, d):
    def lower(i, n):
        if i < n:
            return 0
        r = i-n
        return Q(poch(3*n-K, r)*poch(n-K-r+1, 2*r),
                 poch(2*n+1-K, r)*2**r*poch(2*n+1, r, 2)*factorial(r))

    def upper(n, j):
        if not n <= j <= 2*n:
            return 0
        r = j-n
        return Q((3*j-2*K)*poch(3*n-2*K, r)*poch(n-r+1, 2*r),
                 (3*n-2*K)*poch(2*n+1-K, r)*2**r*poch(2*n+1-2*K, r, 2)*factorial(r))

    def coeff(i, j):
        return 2*choose(i+j-K-1, 2*i-j)+choose(i+j-K-1, 2*i-j-1)

    L = mat(d, d, lower)
    R = mat(d, 2*d, upper)
    D = mat(d, d, lambda i, j: 2/R[i-1, 2*i-1] if i == j else 0)
    C = mat(d, 2*d, coeff)
    require(L*D*R == C, "rectangular factorization")
    R0 = mat(d, 2*d, lambda i, j: R[i-1, j-1]*Q(i, j)*Q(4)**(j-i))
    inv = RMat([row[:d] for row in R0.tolist()]).inv()
    for i in range(1, d+1):
        require(v(D[i-1, i-1])+4*i-1 == 2*g(i)+3, "diagonal")
        require(v(inv[0, i-1]) == g(i), "inverse row")
        for j in range(1, i):
            require(v(L[i-1, j-1]*Q(i, j))+2*(i-j) > 0, "lower factor")
        for j in range(i, 2*i+1):
            cost = v(R0[i-1, j-1])
            require(cost >= int(j > i), "upper factor")
            require(g(i)+cost == b(j)+v(comb(i, j-i))+v(comb(2*i+j-1, i-1)),
                    "weighted column")
    return C


def scaled_matrix(k):
    """Compare with the actual Fourier matrix on 64^j h_j, before division by j."""
    K, d = k//4, k//12
    C = factors(K, d)
    W = mat(d, d, lambda i, j: Q(4)**(i-j)*choose(-3*j, i-j))
    U = mat(d, d, lambda i, j: Q(4)**(i-j)*choose(-K, i-j))
    V = mat(2*d, d, lambda i, j: Q(4)**(i-j)*choose(K-3*j, i-j))
    middle = mat(d, 2*d, lambda i, j: C[i-1, j-1]*4**(i+j)/2)
    fs = forms(k, d)
    basis = mat(d, d, lambda i, j: int(fs[j-1][i]))
    old = basis.inv()*mat(d, d, lambda i, j: int(fs[j-1][i//2]) if i % 2 == 0 else 0)
    correction = mat(d, d, lambda i, j: old[i-1, j-1]*2**(k-1)*Q(64)**(j-i))
    T = hecke(k, [2])[2]
    B = mat(d, d, lambda i, j: int(T[i-1, j-1])*Q(64)**(j-i))
    require(W.inv()*U*middle*V+correction == B, "Fourier matrix")
    numer, denom = B.numer_denom()
    require(denom == 1, "integral scaled matrix")
    return numer


def evaluate(coeffs, x, modulus):
    f = df = 0
    for c in reversed(coeffs):
        df = (df*x+f) % modulus
        f = (f*x+c) % modulus
    return f, df


def lift(f, slope, t, precision):
    scaled = [c << (slope*j) for j, c in enumerate(f)]
    require(min(map(v, scaled)) == t, "minimum coefficient valuation")
    scaled = [c >> t for c in scaled]
    require(evaluate(scaled, 1, 2) == (0, 1), "simple unit root")
    u = digits = 1
    while digits < precision:
        digits = min(2*digits, precision)
        modulus = 1 << digits
        value, derivative = evaluate(scaled, u, modulus)
        u = (u-value*pow(derivative, -1, modulus)) % modulus
    require(evaluate(scaled, u, 1 << precision)[0] == 0, "lift precision")
    return u << slope


def check_rows(rows, d, expected):
    require(max(rows[s][0] for s in range(d)) == expected, "exponent")
    require(rows[-1][0] == expected, "attaining projector")
    # After removing 2^g_s per row, the determinant has valuation v(d!).
    det = Mat([row for _, row in rows]).det()
    require(v(det) == v(factorial(d)), "projector lattice determinant")


def projectors(B):
    d = B.nrows()
    f = list(map(int, B.charpoly().coeffs()))
    slopes = [v(f[d-i-1])-v(f[d-i]) for i in range(d)]
    require(slopes == [2*g(s)+3 for s in range(1, d+1)], "Fourier slopes")
    columns = list(zip(*[list(map(int, row)) for row in B.tolist()]))
    rows = []
    for s, r in enumerate(slopes, 1):
        t = sum(slopes[:s-1])+r*(d-s+1)
        precision = t+6*d+16
        modulus = 1 << precision
        root = lift(f, r, t, precision)
        value, df = evaluate(f, root, modulus)
        require(value == 0 and v(df) == t-r, "derivative at root")
        # Synthetic division by X-root and Horner evaluation at B.
        # This gives the first row of adj(root I-B) modulo 2^precision.
        row = [0]*d
        c = 0
        for i in range(d, 0, -1):
            c = (c*root+f[i]) % modulus
            row = [sum(x*y for x, y in zip(row, col)) % modulus for col in columns]
            row[0] = (row[0]+c) % modulus
        require(precision-v(df)-g(s) > d, "precision for determinant")
        require(min(map(v, row)) >= v(df)+g(s), "integral normalized row")
        cost = max(6*j+v(df)-v(x) for j, x in enumerate(row))
        rows.append((cost, [x >> (v(df)+g(s)) for x in row]))
    expected = 4*d-5+d.bit_count()-v(d)
    check_rows(rows, d, expected)
    require(rows[0][0] == 3*(d.bit_length()-1), "M14")
    if d == 5:
        for bad in [rows[:-1]+[(expected+1, rows[-1][1])],
                    rows[:-1]+[(expected, [0]*d)]]:
            try:
                check_rows(bad, d, expected)
            except ArithmeticError:
                continue
            raise ArithmeticError("corrupted row accepted")
    index = 3*d*(d-1)-sum(g(i)+v(i) for i in range(1, d+1))
    return expected, index


def trace_bound(k, exponent, index):
    E, lattice, primes = LATTICES[k]
    certify(k, E, lattice, primes)
    require(v(E) == exponent, "M15 dyadic exponent")
    d = k//12
    ops = hecke(k, [2, 3, 5])
    T = ops[2]
    I = Mat([[int(i == j) for j in range(d)] for i in range(d)])
    G = gram([I, T, ops[3], T*T-2**(k-1)*I, ops[5]][:d])
    require(v(G.det()) == 2*index, "dyadic trace discriminant")
    factors = list(map(int, G.snf().entries()[::d+1]))
    odd = E >> exponent
    require(prod(factors[-2:]) % odd**2 == 0, "odd trace bound")
    if k == 64:
        def order3(x):
            r = 0
            while x % 3 == 0:
                x //= 3
                r += 1
            return r
        require(list(map(order3, [*factors[-2:], E])) == [8, 14, 7], "at three")


if __name__ == "__main__":
    for a in range(4, 10):
        k = 1 << a
        exponent, index = projectors(scaled_matrix(k))
        if k in LATTICES:
            trace_bound(k, exponent, index)
        print(f"k={k} d={k//12} e2={exponent} I2={index}")
