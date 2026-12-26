"""Exact checks for FLAT_TOP_ALL_DIMENSIONS.md.

Run .venv/bin/python research/factorial/image-rigidity/flat_top_all_dimensions.py
from the repository root. Compiles into a temporary directory.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod
from pathlib import Path
import subprocess
import tempfile

from flint import fmpz_poly

from flat_top_uniform_dimension import require, separates


def row(M, q, m):
    return fmpz_poly([comb(M, i)*prod(range(q, q+i)) for i in range(m+1)][::-1])


def resultant(m, D, n):
    def moment(k):
        return row(k+n-1, (D-1)*k+n, k)
    return int(moment(m).resultant(moment(m+1)))


def interpolate(samples):
    """Integer coefficients of d! times the polynomial on the grid 0..d."""
    d = len(samples)-1
    scale = factorial(d)
    out = fmpz_poly()
    basis = fmpz_poly([scale])
    for i in range(d+1):
        out += samples[0]*basis
        if i < d:
            samples = [y-x for x, y in zip(samples, samples[1:])]
            basis = (basis // (i+1))*fmpz_poly([-i, 1])
    return [int(out[i]) for i in range(d+1)]


def short_orders():
    require(interpolate([1, 0, 1]) == [2, -4, 2])
    require(resultant(1, 2, 2) == 24)
    total = 0
    for m in range(1, 11):
        d = m*(m+1)
        cols = [interpolate([resultant(m, a+2, b+2) for a in range(d+1)])
                for b in range(2*d+1)]
        total += (d+1)*(2*d+1)
        coeffs = [interpolate(c) for c in zip(*cols)]
        require(coeffs[0][0] > 0 and min(map(min, coeffs)) >= 0)
        # One independent evaluation outside the interpolation grid.
        a, b = d+2, 2*d+5
        direct = resultant(m, a+2, b+2)*factorial(d)*factorial(2*d)
        require(direct == sum(v*a**i*b**j for i, col in enumerate(coeffs)
                              for j, v in enumerate(col) if v))
    print("Nonnegative resultant coefficients through order ten, grid points", total)


def check_primes(rows):
    primes = []
    for r in range(5, 16):
        stop = next(x for first, x, _, _ in reversed(rows) if first <= r)
        for m in range(11, stop):
            D = r+1
            p = next(p for p in range(D*(m+1)+1, 3000)
                     if all(p % i for i in range(2, isqrt(p)+1)) and separates(D, m, p))
            primes.append(p)
    print("Additional primes, maximum and dimension residues", len(primes),
          max(primes), sum(primes))


def check_coefficients(binary):
    # Direct cross product including the lower equation term. Works even
    # at small m outside the tested boxes, wherever the intervals stay small.
    for m, n, D in [(12, 4, 7), (15, 2, 10), (13, 30, 17), (8, 7, 23),
                    (11, 2, 193), (13, 48, 1000)]:
        M, q, r = m+n-1, (D-1)*m+n, D-1
        H, G = row(M, q, M), row(M, q, m)
        Hp, Gp = row(M+1, q+r, M+1), row(M+1, q+r, m+1)
        cross = Gp*H-Hp*G
        # row() stores the coefficients in descending index, so the two
        # products have already been reversed. Restore their formal degrees.
        # The degree bound on the reversed cross product is M+m+1.
        L = (M-m)*comb(M, m)*prod(range(q+r, q+r+m+1))
        R = Q(m, M-1)

        def transform(poly, degree):
            return [Q(int(poly[degree]))] + [
                R**i*sum(Q(int(poly[degree-k])*comb(i-1, k-1), q**k)
                         for k in range(1, min(i, degree)+1))
                for i in range(1, 33)]

        require(cross.degree() <= M)
        num = transform(cross, M)
        den = transform(H, M)
        require(den[0] == 1)
        got = subprocess.check_output([binary, "-1", str(m), str(n), str(D)], text=True)
        require(len(got.splitlines()) == 33)
        for i, line in enumerate(got.splitlines()):
            num[i] -= sum(num[k]*den[i-k] for k in range(i))
            value = (Q(m, m+1) if i == 0 else 0)-Q(m, L)*num[i]
            low, high = map(int, line.split())
            require(low <= value*2**50 <= high)
    print("Direct cross products agree through degree 32 in six controls")


def angular(binary):
    text = subprocess.check_output([binary], text=True)
    print(text, end="")
    rows = []
    for line in text.splitlines():
        terms = line.replace(",", "").split()
        rows.append((int(terms[2]), int(terms[5]), Q(terms[7]), int(terms[9])))
    require([a for a, *_ in rows] == [5, 6, 7, 9, 12, 16, 32, 64])
    require(all(m == 11 for r, m, _, _ in rows if r >= 16))
    for r, m, rho, degree in rows:
        require(m >= 11 and 1 < rho <= 3)
        tail = 10**6*((degree+2)/(rho-1)+1/(rho-1)**2)/rho**degree
        require(tail < Q(1, 100))
    check_coefficients(binary)
    check_primes(rows)
    jobs = [(5, i, 256) for i in reversed(range(256))]
    jobs += [(r, 0, 1) for r in range(6, 192)] + [(0, 0, 1)]

    def verify(job):
        return int(subprocess.check_output([binary, *map(str, job)], text=True))

    with ThreadPoolExecutor(max_workers=8) as pool:
        counts = list(pool.map(verify, jobs))
    require(min(counts) > 0)
    print("Accepted boxes for r=5, 6..191 and >=192",
          sum(counts[:256]), sum(counts[256:-1]), counts[-1])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"verify"
        cpp = Path(__file__).with_name("flat_top_angular_certificate.cpp")
        subprocess.run(["g++", "-std=c++20", "-O3", str(cpp), "-o", str(exe)], check=True)
        angular(exe)
    short_orders()
