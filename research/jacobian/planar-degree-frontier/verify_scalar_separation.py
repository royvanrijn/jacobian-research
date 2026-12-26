#!/usr/bin/env python3
"""Verify separation of the five scalar classes by seventeenth powers."""

from flint import fmpz_mod_mat, fmpz_mod_ctx, fmpz_mod_poly_ctx
from sympy import isprime

P = 5441
# E, F in ascending powers in the monic, next-to-leading coefficient one gauge.
DATA = (
    ([2547, 2035, 2303, 2852, 537, 3246, 1, 1],
     [784, 4715, 444, 2159, 1647, 518, 3380, 2870, 1736, 24, 16]),
    ([3043, 5113, 1080, 140, 2519, 3369, 1, 1],
     [3737, 2581, 1253, 4216, 4124, 2715, 1443, 3449, 4997, 3786, 2524]),
    ([2464, 2719, 561, 1915, 906, 1479, 1, 1],
     [2047, 4802, 4814, 2492, 701, 816, 5119, 895, 751, 2201, 3281]),
    ([3147, 1658, 2032, 4994, 1939, 532, 1, 1],
     [4784, 179, 5245, 4205, 4208, 442, 2079, 1300, 3171, 1041, 694]),
    ([2535, 1286, 347, 3771, 674, 5130, 1, 1],
     [5353, 2983, 4755, 888, 1141, 2125, 2402, 1300, 2611, 1226, 2631]),
)


def check():
    assert isprime(P) and (P-1) % 17 == 0
    R = fmpz_mod_poly_ctx(P)
    x = R.gen()

    def H(e, f):
        return e*f+2*x*e*f.derivative()-3*x*e.derivative()*f

    powers = []
    for e, f in DATA:
        E, F = R(e), R(f)
        assert E.degree() == 7 and E[6] == E[7] == 1 and F.degree() == 10
        assert H(E, F) == 1
        columns = [H(x**i, F) for i in range(6)] + [H(E, x**i) for i in range(11)]
        rows = [[int(c[j]) for c in columns] for j in range(17)]
        assert fmpz_mod_mat(rows, fmpz_mod_ctx(P)).rank() == 17
        powers.append(pow(int(F[10]), (P-1)//17, P))
    assert powers == [1190, 2670, 2609, 5126, 3340] and len(set(powers)) == 5


if __name__ == "__main__":
    check()
    print("Five simple lifts with distinct seventeenth-power classes verified at 5441.")
