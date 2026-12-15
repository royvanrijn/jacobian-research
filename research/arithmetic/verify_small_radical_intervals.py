"""Finite identity tests for the two interval notes. Run with Python 3."""
from math import gcd, isqrt, prod


def factors(n):
    result = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        result[n] = 1
    return result


def block(n, j):
    return prod(p for p, e in factors(n).items() if e == j)


def full_and_cover():
    full = []
    count = 0
    for n in range(1, 120001):
        f = factors(n)
        for k in range(2, 7):
            if any(e < k for e in f.values()):
                continue
            count += 1
            a = prod(p ** (e // k - bool(e % k)) for p, e in f.items())
            blocks = [prod(p for p, e in f.items() if e % k == j)
                      for j in range(1, k)]
            b = prod(blocks)
            assert n == a**k * prod(u ** (k + j) for j, u in enumerate(blocks, 1))
            assert prod(f) <= a * b and (a * b)**k * b <= n
            if k == 2:
                full.append(n)
    pairs = 0
    for top in range(2, 321):
        for n in range(1, top):
            g = gcd(n, top)
            u, v, w = n // g, (top - n) // g, top // g
            c = prod(factors(n)) * v
            assert u + v == w and gcd(u, w) == 1
            assert prod(factors(top)) * c % prod(factors(u * v * w)) == 0
            assert c * top == w * prod(factors(n)) * (top - n)
            pairs += 1
    print(count, "full decompositions,", pairs, "primitive reductions")
    return set(full)


def replacements():
    tests = [0, 0, 0]
    for a, d in [(1, 3), (2, 5), (1, 2), (3, 5), (2, 3), (4, 5)]:
        for j in range(1, 6):
            outputs = {}
            for m in range(1, 181):
                if block(m, j) != 1:
                    continue
                rm = prod(factors(m))
                for u0 in (5, 11, 19, 30):
                    original = [u for u in range(u0 + 1, 2*u0 + 1)
                                if u**j <= 2*u0**j and gcd(u, m) == 1
                                and prod(factors(u)) == u
                                and (rm*u)**d <= (m*u**j)**a]
                    if not original:
                        continue
                    up = j*a > d
                    window = range(2*u0 + 1, 4*u0 + 1) if up else range(u0//2 + 1, u0 + 1)
                    for v in window:
                        if gcd(m, v) > 1 or prod(factors(v)) != v:
                            continue
                        n = m * v**j
                        assert prod(factors(n))**d <= n**a
                        assert block(n, j) == v
                        assert outputs.setdefault(n, (m, v)) == (m, v)
                        tests[(j*a > d) - (j*a < d) + 1] += 1
    assert min(tests) > 0
    print(tests, "replacements for negative, zero and positive j*theta-1")


def rotations(full):
    kernels = [b for b in range(2, 120001) if b**3 <= 120000 and prod(factors(b)) == b]
    steps = 0
    for q in range(1, 345):
        for length in (1, 2, 7, 23):
            if (q+length)**2 > 120000:
                continue
            expected = sum(q*q <= n < (q+length)**2 for n in full)
            predicted = length + sum(isqrt((q+length)**2 // b**3) - isqrt(q*q // b**3)
                                     for b in kernels)
            assert predicted == expected
            steps += 1
    # Rational rotations on an exact grid test arc intersections including wraparound.
    arcs = 0
    for d in range(3, 58):
        for a in range(1, (d+1)//2):
            for lag in range(1, 32):
                r = (lag*a) % d
                overlap = sum(x >= d-a and (x+r) % d >= d-a for x in range(d))
                assert overlap == max(0, a-min(r, d-r))
                assert sum((d*((x+lag*a)//d) - lag*a)**2 for x in range(d)) == d*r*(d-r)
                arcs += 1
    print(steps, "square windows,", arcs, "arc and variance tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    occupants = full_and_cover()
    replacements()
    rotations(occupants)
