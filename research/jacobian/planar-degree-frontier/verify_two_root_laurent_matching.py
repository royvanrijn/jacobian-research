#!/usr/bin/env python3
"""Check all 5 x 5 x 5 middle-band tests by reduction at 4021."""

from functools import lru_cache

from flint import nmod_poly
import sympy as sp

PRIME = 4021
# E, F in ascending order, with E monic, [t^6] E = 1 and H(E,F) = 1.
DATA = (
    ([3026, 2150, 3218, 1552, 2493, 694, 1, 1],
     [2550, 2247, 2260, 959, 3025, 3898, 4018, 3767, 51, 3077, 711]),
    ([2127, 487, 658, 1232, 1943, 344, 1, 1],
     [2278, 1942, 113, 1024, 682, 1118, 3924, 1926, 1558, 2875, 3257]),
    ([197, 1308, 1433, 3797, 2133, 1893, 1, 1],
     [2184, 74, 2252, 2081, 2472, 1725, 2540, 3914, 715, 2686, 3131]),
    ([3524, 2922, 3803, 597, 3225, 1700, 1, 1],
     [1966, 1388, 563, 2338, 3426, 3245, 3799, 4000, 1577, 3086, 717]),
    ([1049, 1191, 1181, 2740, 3989, 1317, 1, 1],
     [23, 1842, 1494, 1597, 3046, 3757, 2697, 3859, 2590, 962, 3322]),
)


def check_lift(e, f):
    t = sp.Symbol("t")
    E = sum(c * t**i for i, c in enumerate(e))
    F = sum(c * t**i for i, c in enumerate(f))

    def H(a, b):
        return sp.expand(a*b + 2*t*a*b.diff(t) - 3*t*b*a.diff(t))

    assert e[6:] == [1, 1] and f[-1] % PRIME
    assert sp.Poly(H(E, F) - 1, t, modulus=PRIME).is_zero
    columns = [H(t**i, F) for i in range(6)] + [H(E, t**j) for j in range(11)]
    return sp.Matrix(17, 17, lambda i, j: columns[j].coeff(t, i)).det() % PRIME


def base(x):
    return nmod_poly([int(x)], PRIME)


def rational(q):
    num, den = sp.fraction(q)
    return int(num) * pow(int(den), -1, PRIME) % PRIME


def middle_columns():
    """Compute each monomial's contribution to (1,b,b^2,l,alpha^2)."""
    z, b, l, a = sp.symbols("z b l a")
    v = sp.Rational(2, 13)*z**2 + b
    eta = -sp.Rational(4, 39)*z**3 + l*z
    entries = []
    for m in range(0, 15, 2):
        p = z**m
        u = v*p.diff(z) - v.diff(z)*p/2
        w = (v*u.diff(z) - v.diff(z)*u/4)/2 + eta*p.diff(z) - 2*(eta.diff(z) + 5*a)*p/3
        assert sp.expand(w).coeff(z, 16) == int(m == 14)
        for (i, j, k, n), q in sp.Poly(w, z, b, l, a).terms():
            assert i % 2 == 0 and i <= 16
            col = [1, b, b**2, l, a].index(b**j*l**k*a**n)
            if 0 < i < 16:
                entries.append((col, i//2-1, m//2, rational(q)))

    def evaluate(e, scale):
        columns = [[base(0) for _ in range(7)] for _ in range(5)]
        for col, row, j, factor in entries:
            columns[col][row] += scale**(7-j) * (e[j]*factor % PRIME)
        return columns

    return evaluate


def determinant(columns):
    @lru_cache(None)
    def sub(I):
        if not I:
            return base(1)
        row = len(I) - 1
        return sum((-1)**(row+i) * columns[j][row] * sub(I[:i]+I[i+1:])
                   for i, j in enumerate(I))

    return sub(tuple(range(7)))


def main():
    assert sp.isprime(PRIME) and len({tuple(e) for e, _ in DATA}) == 5
    assert [check_lift(e, f) for e, f in DATA] == [1143, 3403, 615, 1197, 221]
    fifth_roots = [a for a in range(PRIME) if pow(a, 5, PRIME) == 1]
    assert len(fifth_roots) == 5
    delta = nmod_poly([0, 1], PRIME)
    columns = middle_columns()
    cases = 0
    for i, (e, f) in enumerate(DATA):
        left = columns(e, base(1))
        diagonal = sp.Matrix(7, 4, lambda r, c: int(left[c+1][r][0]))
        assert diagonal.to_DM().convert_to(sp.GF(PRIME)).rank() == 4
        for j, (ee, ff) in enumerate(DATA):
            right = columns(ee, delta)
            modulus = delta**17 - (ff[-1] * pow(f[-1], -1, PRIME) % PRIME)
            if i == j:
                assert modulus % (delta - 1) == 0
                modulus = modulus // (delta - 1)
            assert modulus.degree() == 17 - int(i == j)
            for psi in fifth_roots:
                last = [x - y*psi for x, y in zip(left[4], right[4])]
                matrix = left[1:4] + right[1:4] + [last]
                rhs = [y - x for x, y in zip(left[0], right[0])]
                det = determinant(matrix) % modulus
                num1 = determinant([rhs] + matrix[1:]) % modulus
                num2 = determinant([matrix[0], rhs] + matrix[2:]) % modulus
                assert det.gcd(modulus).degree() == 0, (i, j, psi)
                assert (num1**2 - num2*det).gcd(modulus).degree() == 0, (i, j, psi)
                cases += 1
    assert cases == 125
    print("Five simple lifts, five diagonal ranks and 125 off-diagonal polynomial tests verified.")


if __name__ == "__main__":
    main()
