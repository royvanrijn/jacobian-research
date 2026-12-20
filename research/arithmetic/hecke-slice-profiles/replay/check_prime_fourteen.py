#!/usr/bin/env python3
"""Thirteen unramified cubic characters and a fourteenth Hecke direction.

Python 3. No tables, class group routine or modular forms required. The search
used the x coordinates n/d^2 in Rubinstein's mestre_rank_17.tsv.gz, line 5474
(including the header), collection of 2026-12-08, compressed SHA-256
82f754e31029e83b278ea0c12c88214cd4f5ddb8ec10bf50815c65e8409e8cca.
https://math.uwaterloo.ca/~mrubinst/elliptic_curves/index.html#mestre
The checker uses only the integer pairs below. No rank assertion is imported.
"""
from functools import cache
from math import gcd, isqrt

P = 9150211199044732107852562243564202986835133128423
U, V, W = 5, -3014625194819268192, 2277342231454624604806748160
PAIRS = [
    (128328863922, 1), (7626258134, 1), (1296264336, 1), (366200171266, 25),
    (347293522504, 57), (-141229203246, 49), (-670899675318, 61),
    (-1533106462296, 55), (-398265942283, 28), (50675795, 1), (139274954, 1),
    (236367728, 1), (281278494, 1), (317563059, 1), (779886054, 1),
    (-82452714759, 16), (-879413016, 5),
]
LINEAR = [(4*n, d*d) for n, d in PAIRS]
GOOD = [5, 29, 53, 59, 61, 67, 71, 73, 79, 89, 101, 103, 113]
FACTORS = {
    P: (2, 17, 41, 59, 367, 4032973706576233, 75166595106110084058694087),
    4032973706576233: (2, 3, 11, 19, 5449, 12007, 12289),
    75166595106110084058694087: (2, 3, 7, 17, 13127, 51437, 155914156695301),
    155914156695301: (2, 3, 5, 37, 22907, 613189),
}


@cache
def prime(n):
    """Lucas criterion, proving the full order n-1 at every prime divisor."""
    if n < 10**6:
        return n > 1 and all(n % k for k in range(2, isqrt(n)+1))
    m = n-1
    for q in FACTORS[n]:
        assert prime(q) and m % q == 0
        while m % q == 0:
            m //= q
        assert any(pow(a, n-1, n) == 1 and
                   gcd(pow(a, (n-1)//q, n)-1, n) == 1 for a in range(2, 101))
    return m == 1


def f(x):
    return ((x+U)*x+V)*x+W


def df(x):
    return (3*x+2*U)*x+V


def norm(a, b):
    return a**3+U*a*a*b+V*a*b*b+W*b**3


def val(x, q):
    assert x != 0
    j = 0
    while x % q == 0:
        j += 1
        x //= q
    return j


def roots(q, digits=28):
    """Only for the index primes. Keep disjoint Hensel balls."""
    residues, modulus = [0], 1
    for _ in range(digits):
        residues = [r+i*modulus for r in residues for i in range(q)
                    if f(r+i*modulus) % (modulus*q) == 0]
        modulus *= q
    balls = []
    for r in residues:
        s = val(df(r), q)
        assert 2*s < digits and f(r) % modulus == 0
        precision = digits-s
        if all((r-z) % q**min(precision, k) for z, k in balls):
            balls.append((r, precision))
    return balls


def mask(bits):
    return sum((bit % 2) << i for i, bit in enumerate(bits))


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            k = value.bit_length()
            if k not in pivots:
                pivots[k] = value
                break
            value ^= pivots[k]
    return len(pivots)


def local_rows(q):
    balls = roots(q)
    assert len(balls) == (1 if q == 19 else 3)
    for r, k in balls:
        values = [a-b*r for a, b in LINEAR]
        v = [val(t, q) for t in values]
        assert max(v)+2 <= k
        yield mask(v)
        if q == 2:
            yield mask((t >> (j+1)) for t, j in zip(values, v))
        if q == 19:
            # One linear component and one unramified quadratic component.
            assert df(r) % q and pow(-P, (q-1)//2, q) == q-1
            rest = [val(norm(a, b), q)-j for (a, b), j in zip(LINEAR, v)]
            assert all(t >= 0 and t % 2 == 0 for t in rest)
            yield mask(t//2 for t in rest)


def frobenius(q):
    assert prime(q) and 1824*P % q
    r, = [r for r in range(q) if f(r) % q == 0]
    # The other factor is Z^2 + hZ + k. Its norm computes the residue bit.
    h = U+r
    k = V+r*h
    assert (W+r*k) % q == 0 and pow(h*h-4*k, (q-1)//2, q) == q-1
    values = [pow(a*a+a*b*h+b*b*k, (q-1)//2, q) for a, b in LINEAR]
    assert all(t in (1, q-1) for t in values)
    return mask(t == q-1 for t in values)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert prime(P) and P % 8 == 7
    assert all(f(i) % 7 for i in range(7))
    disc = U*U*V*V-4*V**3-4*U**3*W-27*W*W+18*U*V*W
    assert disc == -P*(2**5*3*19)**2
    for a, b in LINEAR:
        assert gcd(a, b) in (1, 2, 4)
        n = norm(a, b)
        assert n > 0 and isqrt(n)**2 == n
    local = [r for q in (2, 3, 19) for r in local_rows(q)]
    rows = [frobenius(q) for q in GOOD]
    assert rank(local) == 4 and len(GOOD) == 13
    assert rank(local+rows) == len(LINEAR) == 17
    print("PASS prime", P, "discriminant", -P, "index 1824, split at 2")
    print("Local masks", local, "rank", rank(local))
    print("Degree-two masks", rows, "stacked rank", rank(local+rows))
    print("PASS class rank >= 13, embedding dimension >= 14")


if __name__ == "__main__":
    main()
