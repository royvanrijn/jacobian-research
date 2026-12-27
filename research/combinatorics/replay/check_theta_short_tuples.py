"""Finite controls for THETA_SHORT_TUPLES.md. Run from the root with sage -python."""
from bisect import bisect_right
from fractions import Fraction
from itertools import combinations, product
from math import comb

from sage.all import RealIntervalField
from check_theta_consecutive import LIMIT, readings


def weights():
    # Compare coefficients in powers of u with the binomial tail formula.
    for radius in (Fraction(3, 2), Fraction(7, 5), Fraction(961, 960)):
        p = 1 - radius**-2
        for degree in range(10):
            tails = [sum(comb(degree, a)*p**a*(1-p)**(degree-a)
                         for a in range(j, degree+1)) for j in range(degree+1)]
            for m in range(17):
                q = sum((-1)**j*b*comb(m, j) for j, b in enumerate(tails))
                # z(u)^m = (1+R*u)^m / (1+u/R)^m
                coeff = [sum(comb(m, i)*radius**i*(-1)**(n-i)
                             * (comb(m+n-i-1, n-i) if m else int(n == i))
                             / radius**(n-i) for i in range(min(n, m)+1))
                         for n in range(degree+1)]
                assert q == sum(c*(-1/radius)**n for n, c in enumerate(coeff))
                assert abs(q-int(m == 0)) <= radius**(m-degree)/(radius-1)
    print("Three radii, degrees 0 to 9, extra counts 0 to 16")


def parity_blocks():
    for k in (2, 4):
        for d in (2, 3, 4):
            blocks = []
            for part in product(range(k), repeat=d):
                last = 1
                for x in part:
                    last ^= x
                blocks.append((*part, last))
            for which in combinations(range(d+1), d):
                assert len({tuple(b[i] for i in which) for b in blocks}) == k**d
            assert all(any(b) for b in blocks)
    print("Parity blocks for two and four letters through order four")


def sign(u, x):
    return (-1)**((u & x).bit_count())


def pairs(primes, words):
    # Every pair in the dyadic window. The two independent bits index the letters.
    x = LIMIT//2
    radius = 1720*RealIntervalField(100)(x).log()
    assert radius.lower().floor() == radius.upper().floor()
    h = int(radius.lower().floor())
    lo = bisect_right(primes, x)
    hist = []
    for i in range(lo, len(primes)):
        for j in range(i+1, len(primes)):
            if primes[j]-primes[i] > h:
                break
            m = j-i-1
            if len(hist) <= m:
                hist.append([0]*16)
            hist[m][4*words[i]+words[j]] += 1
    print("Primes, span, largest extra count", len(primes)-lo, h, len(hist)-1)
    moments = []
    for r in range(len(hist)):
        counts = [sum(comb(m, r)*row[i] for m, row in enumerate(hist))
                  for i in range(16)]
        signed = [sum(n*sign(u, i) for i, n in enumerate(counts)) for u in range(16)]
        assert all(sum(sign(u, i)*n for u, n in enumerate(signed)) == 16*counts[i]
                   for i in range(16))
        moments.append(signed)
    # Exact finite inclusion-exclusion. No asymptotic truncation is used here.
    isolated = [sum((-1)**j*row[u] for j, row in enumerate(moments)) for u in range(16)]
    assert all(sum(sign(u, i)*n for u, n in enumerate(isolated)) == 16*hist[0][i]
               for i in range(16))
    assert sum(hist[0]) == sum(primes[i+1]-primes[i] <= h for i in range(lo, len(primes)-1))
    sample = [(row[0], max(map(abs, row[1:]))) for row in moments[:4]]
    print("Unsigned count and largest absolute signed count", sample)
    print("Consecutive pairs in span", sum(hist[0]), min(hist[0]), max(hist[0]))
    assert (len(primes)-lo, h, len(hist)-1) == (496315, 39604, 7)
    assert sample == [(894727, 2717), (707380, 2180), (322572, 2448), (94193, 1949)]
    assert (sum(hist[0]), min(hist[0]), max(hist[0])) == (431980, 26599, 27206)
    bound = x/(860*RealIntervalField(100)(x).log())
    assert 2717*8*16*2 > bound  # Test (2) fails here even for J=1.


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    weights()
    parity_blocks()
    pairs(*readings())
