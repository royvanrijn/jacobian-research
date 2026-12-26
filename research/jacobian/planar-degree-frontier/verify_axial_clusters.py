#!/usr/bin/env python3
"""Check all axial cluster types at 41, 83 and 97 and the remaining moment rows."""

from math import isqrt, lcm

from flint import nmod_poly


def partitions(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n+1):
        for tail in partitions(n-i, i):
            yield (i, *tail)


def types(s, p):
    def pairs(sign):
        return [(a, u) for a in range(2*s+1) for u in range(5*s+1)
                if 2*u - 5*a == sign*p]

    for large in pairs(-1):
        for small in pairs(1):
            diff = 2*s - large[0] - small[0]
            if diff < 0:
                continue
            assert diff % 2 == 0
            for parts in partitions(diff//2):
                groups = (large, small, *((2*i, 5*i) for i in parts))
                assert sum(a for a, _ in groups) == 2*s
                assert sum(u for _, u in groups) == 5*s
                assert large[0] > s and all(a and u for a, u in groups)
                yield groups


def possible(groups):
    n = lcm(*(a+u-1 for a, u in groups))
    return len({(n//(a+u-1))*(a-1) % 5 for a, u in groups}) == 1


def power(series, exponent, p):
    """Truncated positive or fractional power of a unit with constant term one."""
    assert series[0] == 1 and len(series) < p
    values = [series[0]]
    # F (F^e)' = e F' F^e.
    for i in range(1, len(series)):
        t = sum((((exponent+1)*j-i) % p) * series[j] * values[i-j]
                for j in range(1, i+1))
        values.append(t * pow(i, -1, p))
    return values


def multiply(left, right):
    assert len(left) == len(right)
    return [sum(left[j]*right[i-j] for j in range(i+1)) for i in range(len(left))]


def moment_rows(s, p, groups):
    (a, u), (c, _), *rest = groups
    h = a+u-1
    width = a-s-2
    assert a <= h < p and width >= 0 and len(rest) <= 1
    t = nmod_poly([0, 1], p)
    one = nmod_poly([1], p)
    zeros = [0*t]*(a-2)
    B = power([one, -one, *zeros], c, p)
    if rest:
        B = multiply(B, power([one, -t, *zeros], rest[0][0], p))
    E = power(B, -7*pow(2, -1, p), p)
    C = [v * (h*pow(h-i, -1, p) % p) for i, v in enumerate(E)]
    root = power(B, pow(2, -1, p), p)
    for n in range(a):
        e = (3*a+n-h)*pow(h, -1, p)
        coeffs = multiply(power(C[:n+1], e, p), root[:n+1])
        row = [coeffs[n-j] for j in range(min(n, width)+1)]
        g = row[0]
        for v in row[1:]:
            g = g.gcd(v)
        assert g.degree() == 0, (s, groups, n, g)
    return a


def check():
    cases = {
        6: (3, ((11, 7), (1, 23))),
        12: (14, ((17, 1), (1, 44), (6, 15))),
        14: (14, ((21, 4), (1, 51), (6, 15))),
    }
    for s, (count, survivor) in cases.items():
        p = 7*s-1
        assert p >= 41 and all(p % i for i in range(2, isqrt(p)+1))
        groups = list(types(s, p))
        assert len(groups) == len(set(groups)) == count
        assert [g for g in groups if possible(g)] == [survivor]
        rows = moment_rows(s, p, survivor)
        print(f"p={p} r={2*s} types={count} valuation exclusions={count-1} "
              f"final type={survivor} moment rows={rows}")


if __name__ == "__main__":
    check()
