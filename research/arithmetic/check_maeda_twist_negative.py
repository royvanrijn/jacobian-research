"""M82. Exact tests over F_3 and Q, CPython 3.12.3, standard library."""

from math import isqrt

from check_maeda_twist_nonvanishing import Q, power_sums, residue, sigma, special
from check_maeda_twist_three import (
    I, R, S, TRIANGLE, degree_four, edges, hecke, rank, require, transform,
)


def negative_forms():
    # m is even. The sign of a representative does not affect its value.
    forms = [(a, b, (1+b*b)*pow(a, -1, 27) % 27)
             for a in range(1, 27, 3) for b in range(27)]
    index = {q: i for i, q in enumerate(forms)}
    require(len(index) == 243)

    def column(q):
        sign = 1 if q[0] % 3 == 1 else -1
        return index[tuple(sign*x % 27 for x in q)]

    rows = []
    for terms, expected in (([(I, 1), (S, 1)], 131), (TRIANGLE, 211),
                            ([(I, 1), (R, 1)], 231), (hecke(2), 241), (hecke(7), 242)):
        for q in forms:
            row = [0]*243
            for g, w in terms:
                row[column(transform(q, g))] += w
            rows.append(row)
        require(rank(rows, 243) == expected, expected)

    # Discriminant 77, genus character at -11. The second class contributes
    # the same edge after the sign changes from the character and the path.
    require(9**2 - 77 == 4 and edges(4, 1) == [(1, 4, 0, 1)])
    require((77+4) % 27 == 0)
    anchor = transform((1, 14, -19), (1, 4, 0, 1))
    require(anchor == (1, 18, 1))
    row = [0]*243
    row[column(anchor)] = 2
    require(rank(rows+[row], 243) == 243)

    # A spurious nonzero evaluation at b=0 must be rejected.
    row = [0]*243
    row[column((1, 0, 1))] = 1
    require(rank(rows+[row], 243) == 242)


def reference():
    require(special(69, 2) == -24)
    require(special(-3, 3) == Q(-2, 9) and special(-7, 3) == Q(-16, 7))
    # Direct bracket at 4 and 7, with the Cohen constant term included.
    h0 = Q(-1, 252)
    for n, expected in ((4, -32), (7, -256)):
        h = h0 if n == 4 else special(-3, 3)
        c = 3*(-8*n*special(-n, 3)+240*(28-8*(n-4))*h)
        require(c == expected, n, c)

    for n, l0 in ((4, Q(1, 2)), (7, 1), (19, 1), (31, 3), (40, 2), (55, 4)):
        require(n % 3 == 1 and -Q(power_sums(-n)[1], n) == l0, n)
        ell = special(3*n, 2)
        b = isqrt(3*n)
        siegel = sum(sigma((3*n-v*v)//4, 1) for v in range(-b, b+1)
                     if (3*n-v*v) % 4 == 0)
        require(siegel == -5*ell, n)
        b = isqrt(n//3)
        bracket = n*sum(sigma((n-3*a*a)//4, 1) for a in range(-b, b+1)
                        if (n-3*a*a) % 4 == 0)
        require((bracket-siegel) % 3 == 0 and residue(Q(bracket, -256)-l0, 3) == 0, n)


if __name__ == "__main__":
    degree_four()
    negative_forms()
    reference()
    print("M82 passed. Degree-four rank 186. Negative parity rank 242 of 243, 243 with cycle at 77.")
    print("Bracket at 4 and 7 and six divisor-sum comparisons passed.")
