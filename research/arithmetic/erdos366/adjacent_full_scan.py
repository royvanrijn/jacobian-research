#!/usr/bin/env python3
"""Consecutive integers with prescribed prime orders below a height.

A class is given by a minimum order low(p) for each prime p: a positive integer N is in
the class when v_p(N) >= low(p) for every prime p dividing N.  For a class, a height H
and an order r, the scan lists every N in the class with 1 <= N <= H and tests the
positive neighbors N - 1 and N + 1 for r-fullness.

The two production runs use H = 2^65 - 1 and r = 3:

  six    low(p) = 6.  No hit is exactly the premise `sixScan` of
         Erdos366AdjacentFull.lean.
  order  low(2) = low(3) = 3 and low(p) = 4 for p >= 5.  These are the 3-full integers
         without a prime p >= 5 of order exactly three.  The class contains every
         4-full, 5-full and 6-full integer.

Before the production runs the generator, the fullness test and the scan are compared
with direct factorization of every integer through 10^6, and the scan must find the
consecutive powerful pairs 8y^2, x^2 from x^2 - 8y^2 = 1 below 2^36.

Usage: python3 adjacent_full_scan.py > adjacent-full-scan.txt
"""
import hashlib
import sys

TABLE = 1 << 17
BIG = 10 ** 9


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(n + 1) if sieve[i]]


PRIMES = primes_upto(TABLE)


def iroot(n, k):
    """Floor of the k-th root of n >= 0."""
    if n < 2:
        return n
    x = 1 << -(-n.bit_length() // k)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            return x
        x = y


def is_full(m, r):
    """Exact test that every prime dividing m >= 1 has order at least r.

    Primes are removed in increasing order.  When the next prime p has p^(2r) > c, the
    cofactor c has fewer than 2r prime factors with multiplicity, all at least p.  It is
    then r-full exactly when c = 1 or c = q^e with r <= e < 2r, and such a q is prime.
    """
    c = m
    for p in PRIMES:
        if p ** (2 * r) > c:
            break
        if c % p == 0:
            e = 0
            while c % p == 0:
                c //= p
                e += 1
            if e < r:
                return False
    else:
        if (PRIMES[-1] + 1) ** (2 * r) <= c:
            raise ValueError("prime table too short")
    return c == 1 or any(iroot(c, e) ** e == c for e in range(r, 2 * r))


def full_numbers(height, low):
    """Sorted list of the class members in [1, height]."""
    first = [p ** low(p) for p in PRIMES]
    if any(a > b for a, b in zip(first, first[1:])):
        raise ValueError("least prime powers must increase")
    if first[-1] <= height:
        raise ValueError("prime table too short")
    out = []

    def extend(i, value):
        out.append(value)
        for j in range(i, len(PRIMES)):
            w = value * first[j]
            if w > height:
                break
            while w <= height:
                extend(j + 1, w)
                w *= PRIMES[j]

    extend(0, 1)
    out.sort()
    return out


def scan(height, low, r):
    members = full_numbers(height, low)
    hits = [(n, d) for n in members for d in (-1, 1) if n + d >= 1 and is_full(n + d, r)]
    return members, hits


def constant(k):
    return lambda p: k


def order(p):
    return 3 if p < 5 else 4


CLASSES = {"2": constant(2), "3": constant(3), "4": constant(4), "5": constant(5),
           "six": constant(6), "order": order}


def controls(limit):
    spf = list(range(limit + 2))
    for i in range(2, int((limit + 1) ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 2, i):
                if spf[j] == j:
                    spf[j] = i

    def orders(n):
        found = {}
        while n > 1:
            p = spf[n]
            found[p] = found.get(p, 0) + 1
            n //= p
        return found

    table = [None, {}] + [orders(n) for n in range(2, limit + 2)]
    least = [BIG if not f else min(f.values()) for f in table[1:]]
    for r in (2, 3):
        for n in range(1, limit + 2):
            if is_full(n, r) != (least[n - 1] >= r):
                raise AssertionError(f"fullness test differs at {n}, r={r}")
    for name, low in CLASSES.items():
        direct = [n for n in range(1, limit + 1)
                  if all(e >= low(p) for p, e in table[n].items())]
        if direct != full_numbers(limit, low):
            raise AssertionError(f"generator differs for class {name}")
        for r in (2, 3):
            expected = [(n, d) for n in direct for d in (-1, 1)
                        if n + d >= 1 and least[n + d - 1] >= r]
            if scan(limit, low, r)[1] != expected:
                raise AssertionError(f"scan differs for class {name}, r={r}")
            print(f"control {name:>5} r={r} through {limit}: {len(direct)} members, "
                  f"hits {expected}")

    # Planted cases near the production height.
    large = [p for p in PRIMES if p > 100000][:4]
    for p in large:
        for q in (2, 5, 1009):
            cube = p ** 3 * q ** 3
            if not is_full(cube, 3) or is_full(cube * 7, 3) or is_full(p ** 2 * q ** 3, 3):
                raise AssertionError("planted fullness case failed")
    prime = 2097143
    if not all(prime % p for p in PRIMES if p * p <= prime):
        raise AssertionError("planted base is not prime")
    if not is_full(prime ** 3, 3) or is_full(prime ** 2, 3) or is_full(prime ** 3 * 3, 3):
        raise AssertionError("planted prime cube failed")
    print("control planted 3-full values below 2^65: recognized")

    # Consecutive powerful pairs from the Pell equation x^2 - 8 y^2 = 1.
    height = (1 << 36) - 1
    hits = set(scan(height, constant(2), 2)[1])
    x, y, pell = 3, 1, []
    while x * x <= height:
        pell.append(8 * y * y)
        if (8 * y * y, 1) not in hits or (x * x, -1) not in hits:
            raise AssertionError(f"Pell pair at y={y} missed")
        x, y = 3 * x + 8 * y, x + 3 * y
    print(f"control Pell pairs below 2^36: {pell} all found among {len(hits)} hits")


def production(name, bits, r):
    height = (1 << bits) - 1
    members, hits = scan(height, CLASSES[name], r)
    digest = hashlib.sha256("\n".join(map(str, members)).encode()).hexdigest()
    print(f"class {name} through 2^{bits}-1, neighbors {r}-full: {len(members)} members, "
          f"largest {members[-1]}, list sha256 {digest}")
    print(f"class {name} hits: {hits}")
    return hits


def main():
    sys.setrecursionlimit(10000)
    controls(10 ** 6)
    six = production("six", 65, 3)
    wide = production("order", 65, 3)
    if six or wide:
        raise SystemExit("a pair was found")
    print("No member of either class below 2^65 has a 3-full neighbor.")


if __name__ == "__main__":
    main()
