"""Exact controls for MAEDA_SQUARE_ZERO.md, Python 3.12 and python-flint 0.9.0."""

from math import isqrt

from flint import fmpz_mat as Matrix, nmod_mat, nmod_poly

from check_maeda_projectors import LATTICES, certify, gram, hecke, require


def val(x, p):
    x = int(x)
    require(x != 0, "zero invariant factor")
    a = 0
    while x % p == 0:
        a += 1
        x //= p
    return a


def smith(g, m, p):
    r = Matrix([row[:m] for row in g.tolist()]).snf()
    return [val(r[j, j], p) for j in range(m)]


def weight64():
    exponent, rows, primes = LATTICES[64]
    certify(64, exponent, rows, primes)
    require(exponent == 2**17 * 3**7 * 5 * 7 * 13, "M15 exponent")
    ops = hecke(64, [2, 3, 5])
    t = ops[2]
    identity = Matrix([[int(i == j) for j in range(5)] for i in range(5)])
    operators = [identity, t, ops[3], t*t - 2**63*identity, ops[5]]
    g = gram(operators)
    table = [[smith(g, m, p)[-1] for p in (3, 5, 7, 13)] for m in (3, 4, 5)]
    require(table == [[8, 2, 0, 0], [8, 2, 2, 0], [14, 2, 2, 2]], "R_m")
    require(smith(g, 5, 13) == [0, 0, 0, 0, 2], "trace corank one")

    f = t.charpoly()
    x = nmod_poly([0, 1], 13)
    radical = (x+3)*(x+4)*(x+7)*(x+5)
    require(nmod_poly([int(c) for c in f.coeffs()], 13) == radical*(x+5), "f mod 13")
    require(f.discriminant() % 13**3 == 5*13**2, "discriminant unit")
    require(all(i*i % 13 != 5 for i in range(13)), "nonsplit unit")
    y = identity
    for a in (3, 4, 7, 5):
        y = y*(t+a*identity)
    reduced = nmod_mat([[int(z) % 13 for z in row] for row in y.tolist()], 13)
    require(reduced.rank() == 1 and (reduced*reduced).rank() == 0, "square-zero line")
    require(all(sum((y*b).entries()[::6]) % 13 == 0 for b in operators), "trace kernel")
    print("k=64: rectangular valuations", table, "and nonsplit quadratic at 13")


def quadratic_controls():
    # y=a+b*x with x^2=9u. Exhaust all primitive pairs to precisions 2 and 3.
    for u in (1, 2):
        def survivors(modulus):
            return [(a, b) for a in range(modulus) for b in range(modulus)
                    if (a % 3 or b % 3) and (a*a+9*u*b*b-3*a) % modulus == 0
                    and (2*a-3)*b % modulus == 0]

        require(survivors(9), "square-zero lift through 2e")
        exact = survivors(27)
        require(bool(exact) == (u == 1), "split versus nonsplit")
        for a, b in exact:
            require((2*a-3) % 9 == 0 and (a*a-9*u*b*b) % 27 == 0, "rank one")
        if u == 1:
            require({(a % 3, b % 3) for a, b in exact} == {(0, 1), (0, 2)}, "line choices")

    # Two split factors with x^2=9. On each, y=(3+x)/2 has rank one mod 3.
    g = Matrix([[2, 0], [0, 18]])
    block = Matrix([[g[i % 2, j % 2] if i//2 == j//2 else 0
                     for j in range(4)] for i in range(4)])
    a = smith(block, 4, 3)
    require(a == [0, 0, 2, 2] and min(a[i]+a[3-i] for i in (0, 1)) == 2,
            "paired valuation bound")
    print("p=3: at precision 2 both orders survive, at precision 3 only the split one")


def binary_rank(columns):
    pivots = {}
    for value in columns:
        while value:
            i = value.bit_length()-1
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def odd_ranks():
    # The first nonconstant cutoff n=3, D=1024*n. Bit i is [q^i].
    d = 3072
    limit = 3*d
    mask = (1 << (limit+1))-1
    squares = range(1, isqrt(limit)+1, 2)
    forms = [1]
    for _ in range(d):
        value = 0
        for s in squares:
            value ^= forms[-1] << (s*s)
        forms.append(value & mask)

    # Convert the images of T_3 to Delta-coordinates by triangular elimination.
    low = (1 << (d+1))-1
    t = [0]
    for i in range(1, d+1):
        output = 0
        series = forms[i]
        while series:
            bit = series & -series
            series ^= bit
            j = bit.bit_length()-1
            if j % 3 == 0:
                output ^= 1 << (j//3)
            if 3*j <= d:
                output ^= 1 << (3*j)
        col = 0
        while output:
            bit = output & -output
            j = bit.bit_length()-1
            require(0 < j < i, "degree lowering")
            col ^= bit
            output ^= forms[j] & low
        t.append(col)

    def apply(col):
        out = 0
        while col:
            bit = col & -col
            out ^= t[bit.bit_length()-1]
            col ^= bit
        return out

    # 1+T_3 is a unit by strict lowering, so only T_3 and T_3^2 can lose rank.
    ranks = binary_rank(t), binary_rank(apply(col) for col in t)
    require(10*ranks[0] > 7*d and 100*ranks[1] > 53*d, "M24")
    print("D=3072: ranks of T_3 and its square", ranks)


if __name__ == "__main__":
    weight64()
    quadratic_controls()
    odd_ranks()
