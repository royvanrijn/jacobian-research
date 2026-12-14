"""Exact finite checks of the multiplier count, independent of the analytic bounds."""
from collections import Counter
from math import gcd, isqrt, lcm


def simple(n):
    """Product of primes of valuation exactly one."""
    out, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p:
                out *= p
            while n % p == 0:
                n //= p
        p += 1
    return out*n


def check(limit, k):
    # Generate every square times a cube, allowing duplicate descriptions.
    powerful = set()
    y = 1
    while y**3 <= limit:
        powerful.update(x*x*y**3 for x in range(1, isqrt(limit//y**3)+1))
        y += 1
    full = sorted(powerful)
    actual = Counter()
    for i, a in enumerate(full):
        for j in range(i+1, len(full)):
            step = full[j]-a
            if a+(k-1)*step > limit:
                break
            if all(a+r*step in powerful for r in range(2,k)):
                g = gcd(a,step)
                actual[a//g,step//g] += 1
    # Recover the least multiple of each represented shape and count scales
    # by trial division, independently of the square-times-cube enumeration.
    for (u,v), count in actual.items():
        D = lcm(*(simple(u+i*v) for i in range(k)))
        L = D*D*(u+(k-1)*v)
        expected = sum(D % simple(m) == 0 for m in range(1,limit//L+1))
        if count != expected:
            raise ValueError((limit,k,u,v,count,expected))
    return len(actual), sum(actual.values())


if __name__ == "__main__":
    for length, expected in enumerate([(18,142),(4,31),(1,13),(0,0)],4):
        result = check(100_000, length)
        if result != expected:
            raise ValueError((length,result,expected))
        print(length, *result)
