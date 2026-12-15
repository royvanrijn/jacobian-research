"""Finite inputs for LY13 and LY15. The 96 specializations are examples only."""
from itertools import combinations
from math import gcd, isqrt, prod
import platform

import sympy as sp
from sympy.ntheory.modular import crt

from verify_lyw_degree_ten_mirror_slice import (
    CHARACTERS, F_COEFFS, X_FACTORS, Y_COEFFS, poly, valuation,
)


def check_branch_set(f):
    p = 73
    assert [a % p for a in F_COEFFS] == [44, 62, 56, 39, 32, 61, 62, 39, 21, 13, 67]
    assert int(f.discriminant()) % p == 55
    assert [r for r in range(p) if int(f.eval(r)) % p == 0] == [26]
    leading = int(f.diff().eval(26)) % p
    assert leading != 0
    centered = poly([67, 20, 5, 59, 11, 69, 64, 23, 0, 1])
    # Agreement on F_p certifies this identity since the degrees are <= 10 < p.
    # The homogeneous expression also works at x=0.
    for w in range(p):
        x = w + 41
        value = sum(a * (26*x + 1)**i * x**(10-i) for i, a in enumerate(F_COEFFS))
        assert (value - leading * int(centered.eval(w))) % p == 0
    assert [a for a in range(1, p) if pow(a, 2, p) == 1] == [1, 72]
    assert [a for a in range(1, p) if pow(a, 2, p) == pow(a, 3, p) == 1] == [1]
    print("Branch set at 73: simple roots, unique rational root 26, centered nonic verified.")


def check_box(f):
    c = -2 * Y_COEFFS[0][-1]
    factor, coeffs = X_FACTORS[4]
    assert int(factor * poly(coeffs).eval(4)) % 73 == 20
    assert pow(2, 5, 7) == 4 and {pow(a, 3, 7) for a in range(1, 7)} == {1, 6}
    bad = 3 * abs(c * int(f.discriminant()))
    factors = sp.factorint(bad, limit=10000)
    assert prod(p**e for p, e in factors.items()) == bad
    assert all(p < 2**64 and sp.isprime(p) for p in factors)
    primes = sorted(set(map(int, factors)) | {7})
    b = prod(p**(valuation(c, p)+1) for p in primes)
    conditions = {p: 1 for p in primes if p not in (3, 7)}
    conditions.update({9: 1, 7: 2})
    for q, residue, *_ in CHARACTERS:
        assert q not in primes
        conditions[q] = residue * b**3 * pow(c, -1, q) % q
    n0, modulus = map(int, crt(list(conditions), list(conditions.values())))
    assert modulus == prod(conditions) and len(str(modulus)) == 83
    assert 0 < n0 < modulus and gcd(n0, modulus) == 1
    values = []
    for i in range(12):
        n = n0 + i*modulus
        for j in range(1, 9):
            v = 1 + j*modulus
            assert gcd(n, v) == 1
            r, s = c*n, (b*v)**3
            assert n % 9 == 1 and n % 7 == 2
            assert all(valuation(r, p)-valuation(s, p) == -2*valuation(c, p)-3
                       for p in primes)
            assert all((r-residue*s) % q == 0 for q, residue, *_ in CHARACTERS)
            value = sum(a * r**k * s**(10-k) for k, a in enumerate(F_COEFFS))
            assert value > 0 and isqrt(value)**2 != value
            values.append(value)
    assert all(isqrt(x*y)**2 != x*y for x, y in combinations(values, 2))
    print("83-digit modulus, fifth residue and nonvanishing verified.")
    print("96 coprime examples: valuations, congruences and distinct nonsquare classes passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(f"Python {platform.python_version()}, SymPy {sp.__version__}")
    decic = poly(F_COEFFS)
    check_box(decic)
    check_branch_set(decic)
