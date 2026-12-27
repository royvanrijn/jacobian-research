#!/usr/bin/env python3
"""Exact finite tests for the Pell divisor choices and distance-two towers.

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
    first = {}
    actual = set()
    for t in range(2, LIMIT + 1):
        exponents = Counter(factors(t - 1)) + Counter(factors(t + 1))
        d = prod(p for p, e in exponents.items() if e % 2)
        u = prod(p ** (e // 2) for p, e in exponents.items())
        h = gcd(d, u)
        r, q = d // h, u // h
        k = prod(p for p, e in exponents.items() if e % 2 == 0)
        first.setdefault(d, (t, u, r))
        neighbors = all(e >= 2 for m in (t - 1, t + 1)
                        for e in Counter(factors(m)).values())
        require(neighbors == (t % 2 == 0 and r == 1), ("distance two", t))
        if neighbors:
            actual.add((t, d))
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
    # The first trace seen at each d is fundamental. Generate odd multiples
    # of its period ratio by exact Pell multiplication, without logarithms.
    towers = set()
    for d, (t, u, r) in first.items():
        if t % 2:
            continue
        x, y, j = t, u, 1
        while x <= LIMIT:
            if j % (2 * r) == r:
                towers.add((x, d))
                if r > 1:
                    tally["repaired_distance_two"] += 1
            x, y, j = t * x + d * u * y, u * x + t * y, j + 1
    require(actual == towers, ("tower discrepancy", actual ^ towers))
    tally["distance_two"] = len(actual)
    return dict(sorted(tally.items()))


if __name__ == "__main__":
    print(check())
