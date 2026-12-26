"""Exact finite parts of FLAT_TOP_UNIFORM_DIMENSION.md, from the repository root.

.venv/bin/python research/factorial/image-rigidity/flat_top_uniform_dimension.py
"""
from math import comb, isqrt, prod

import numpy as np
from flint import fmpz_poly, nmod_poly


def require(condition):
    if not condition:
        raise ArithmeticError("certificate failure")


def shift_controls():
    # Direct expansions for (2) and the positive-power truncation (7).
    # In (7) use c=m*z and clear E*m^(r+1) before comparison.
    x = fmpz_poly([0, 1])

    def full(M, q):
        return fmpz_poly([comb(M, i)*prod(range(q, q+M-i)) for i in range(M+1)])

    count = 0
    for m in (1, 3, 10):
        for n in (2, 3, 7, 15):
            for d in (2, 3, 4, 5, 9):
                M, q, r = m+n-1, (d-1)*m+n, d-1
                sigma = M+q
                h, upper = full(M, q), full(M+1, q+r)
                a0, a = x**0, -q*x**0
                b0, b = -x**0, (sigma+1)*x**0
                for j in range(1, r):
                    a0, a = a, (x-sigma-j-1)*a + x*(q+j-1)*a0
                    b0, b = b, (x-sigma-j-1)*b + x*(q+j-1)*b0
                factor = (-1)**r * prod(range(q, q+r))
                require(factor*upper == (x*a-sigma*b)*h + x*b*h.derivative())
                tail = fmpz_poly([h[i] for i in range(n-1)])
                tail_plus = fmpz_poly([upper[i] for i in range(n-1)])
                residual = (x*a-sigma*b)*tail + x*b*tail.derivative() - factor*tail_plus
                rebuilt = fmpz_poly([])
                value = h[n-2]
                for i in range(r+1):
                    part = x*a - (sigma-n+2+i)*b
                    for k in range(i+1, r+1):
                        rebuilt += value*part[k]*x**(n-2+k-i)
                    value, rem = divmod(value*(n-2-i)*(q+m+1+i), m+2+i)
                    require(rem == 0)
                require(rebuilt == residual)
                if d == 4:
                    require(residual.degree() == n and residual[n] == -(m+1)*(M+1)*h[n-2])
                if d == 5:
                    require(residual.degree() == n+1 and residual[n+1] == -(m+1)*(M+1)*h[n-2])
                    require(residual[n] == -5*(3*m+n+1)*residual[n+1])
                    require(b[2] == -(11*m+5*n+3)*b[3])
                count += 1
    print(f"shift and truncation controls: {count} exact cases")


def unit_part(d, k, n, p, inverse):
    # Coefficients in descending order. Remove only trailing zeroes.
    coefficients = [1]
    for i in range(1, k + 1):
        coefficients.append(coefficients[-1] * (n + k - i)
                            * (n + (d - 1)*k + i - 1) * inverse[i] % p)
    while coefficients[-1] == 0:
        coefficients.pop()
    return nmod_poly(coefficients[::-1], p)


def separates(d, m, p):
    # When p divides n+s-1, the positive slopes can coincide.
    for s in range(1, m + 1):
        a = d*m - s + 1
        if ((m+1)*prod(range(a-s, a-s+d)) - (m+1-s)*prod(range(a, a+d))) % p == 0:
            return False
    inverse = [0] + [pow(i, -1, p) for i in range(1, m + 2)]
    for n in range(p):
        lower = unit_part(d, m, n, p, inverse)
        upper = unit_part(d, m+1, n, p, inverse)
        if lower.gcd(upper).degree() > 1:
            return False
    return True


def short_orders():
    # Test the coefficient recurrence directly, including zero residues.
    for k in (3, 4):
        for n in range(23):
            values = [comb(n+k-1, i)*prod(range(n+3*k, n+3*k+i)) % 23
                      for i in range(k+1)]
            while values[-1] == 0:
                values.pop()
            require(unit_part(4, k, n, 23, [0, 1, 12, 8, 6])
                    == nmod_poly(values[::-1], 23))
    require(not separates(4, 2, 17))  # equal endpoint ratios at s=2
    for d in (2, 3, 4, 5):
        stop = 500 if d == 5 else 200
        primes = []
        for m in range(3, stop):
            p = next(p for p in range(d*(m+1)+1, 3000)
                     if all(p % i for i in range(2, isqrt(p)+1)) and separates(d, m, p))
            primes.append(p)
        print(f"D={d} orders 3..{stop-1}: {len(primes)} primes, maximum {max(primes)}, "
              f"{sum(primes)} dimension residues")


def long_orders():
    limit = 2**24
    size = limit + 16384
    sieve = np.ones(size, dtype=bool)
    sieve[:2] = False
    for p in range(2, isqrt(size-1)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve).tolist()
    counts = np.cumsum(sieve[:655361], dtype=np.int64)
    rhs = 100
    for m in range(1, 2**17):
        rhs *= m
        if m >= 200:
            d, bits = (4, 24) if m < 500 else (5, 30)
            degree = m - 6 - int(counts[d*m])
            require(rhs.bit_length() <= bits*degree)
    print("deletion bounds verified for 200..499 and 500..131071")

    bits = np.zeros(size, dtype=np.uint8)
    for p in primes:
        bits[p] = p.bit_length()-1
    # Prime-only interval (x,x+a] for x<10a.
    prime_prefix = np.cumsum(bits, dtype=np.int64)
    a = 200
    while a < 16384:
        small = int((prime_prefix[2*a:11*a] - prime_prefix[a:10*a]).min())
        require(small >= 175)
        # One prime >10a per integer, never repeated within a window.
        bits.fill(0)
        for p in primes:
            if p > 10*a:
                bits[p::p] = p.bit_length()-1
        prefix = np.cumsum(bits, dtype=np.int64)
        large = int((prefix[11*a:limit+a] - prefix[10*a-1:limit-1]).min())
        require(large >= 175)
        print(f"a={a}: minimum bit sums {small}, {large}")
        a *= 2
    bound = int((prime_prefix[32768:limit+16384] - prime_prefix[16384:limit]).min())
    require(bound >= 175)
    print(f"m>=16384 below 2^24: minimum prime bit sum {bound}")
    del bits, prefix, prime_prefix

    # Every interval of 500 integers contains one whole aligned block.
    # Split into chunks to keep memory bounded. All chunks except the last
    # consist of an integral number of blocks of length 250.
    minimum = 250
    for lo in range(limit, 2**30, 250*500000):
        stop = min(lo+250*500000, 2**30+500)
        marks = np.zeros(stop-lo, dtype=np.uint8)
        for p in primes:
            if 655360 < p < limit:
                marks[(-lo) % p::p] = 1
        blocks = marks[:len(marks)//250*250].reshape(-1, 250)
        minimum = min(minimum, int(blocks.sum(axis=1, dtype=np.int16).min()))
    require(minimum >= 12)
    print(f"minimum marked entries per 250: {minimum}")

    # For q<2^27, m>=2^17 use actual primes in blocks of 2^16.
    size = 2**27 + 2**17
    flags = np.ones(size, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(size-1)+1):
        if flags[p]:
            flags[p*p::p] = False
    minimum = int(flags[limit:].reshape(-1, 2**16).sum(axis=1, dtype=np.int64).min())
    require(minimum >= 9)
    print(f"minimum primes per 65536: {minimum}")


if __name__ == "__main__":
    shift_controls()
    short_orders()
    long_orders()
