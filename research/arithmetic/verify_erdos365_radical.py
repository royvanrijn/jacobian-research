#!/usr/bin/env python3
"""Exact finite tests for the Pell divisor choices in (365.R1)--(365.R5).

Run from the repository root with Python 3 and the standard library:
    python3 research/arithmetic/verify_erdos365_radical.py
Include every positive integral Pell solution with squarefree D > 1 and
2 <= T <= 100000. Test theta = 1/64 without floating point arithmetic.
No asymptotic or uniform-count assertion is tested.
"""

from collections import Counter
from math import gcd, prod

from verify_arithmetic_endpoint_joint_controls import primes_through, require

LIMIT = 100_000


def check():
    least = list(range(LIMIT + 2))
    for p in reversed(primes_through(LIMIT + 1)):
        for n in range(p, LIMIT + 2, p):
            least[n] = p

    def factors(n):
        while n > 1:
            yield least[n]
            n //= least[n]

    tally = Counter()
    for t in range(2, LIMIT + 1):
        exponents = Counter(factors(t - 1)) + Counter(factors(t + 1))
        d = prod(p for p, e in exponents.items() if e % 2)
        u = prod(p ** (e // 2) for p, e in exponents.items())
        h = gcd(d, u)
        r, q = d // h, u // h
        k = prod(p for p, e in exponents.items() if e % 2 == 0)
        radical = prod(set(exponents).union(factors(t)))
        require(d > 1 and 1 + d * u**2 == t**2, ("Pell", t))
        require(radical == d * k * prod(set(factors(t))), ("support", t))
        require(radical**2 * d < t**4 * r**2, ("R3", t))
        rq = prod(set(factors(q)))
        require(rq % k == 0 and radical % rq == 0, ("fixed Q", t))
        if gcd(d, q) > 1:
            tally["overlap"] += 1

        if t**64 >= d**65:
            tally["large_trace"] += 1
        elif r**64 <= d**31:
            tally["small_R"] += 1
        elif h**128 < d**33:
            tally["small_H"] += 1
        else:
            b = 1
            for p in factors(h):
                require(p == 2 or (t - 1) % p**3 == 0 or (t + 1) % p**3 == 0,
                        ("cube", t, p))
                b *= p
                if b**64 * d**31 >= r**64:
                    break
            require(h % b == 0 and b**64 * d**31 >= r**64, ("threshold", t))
            require(b**48 * d**7 <= (2 * r)**48, ("last prime", t))
            tally["selected_H_divisor"] += 1

        a = 1
        primes_r = sorted(p for p, e in exponents.items() if e == 1)
        require(prod(primes_r) == r, ("period support", t))
        for p in primes_r:
            if p**8 > r or a**8 >= r:
                break
            a *= p
        b = r // a
        require(r == a * b and a**4 <= r, ("discard", t))
        if a**8 >= r:
            require(b**8 <= r**7, ("small divisor count", t))
            tally["short_range"] += 1
        else:
            require(all(p**8 > r for p in primes_r if b % p == 0), ("rough divisor", t))
            tally["rough"] += 1
    return dict(sorted(tally.items()))


if __name__ == "__main__":
    print(check())
