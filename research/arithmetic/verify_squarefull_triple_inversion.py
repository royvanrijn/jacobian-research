"""Finite check of the primitive square-full conic inversion at height 30000."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod

X = 30_000
Y = (1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19)


def direct_counts():
    # Build the actual entries first, without using the transformed conics.
    entries = {x*x*y**3: y for y in Y for x in range(1, isqrt(X // y**3) + 1)}
    return Counter((entries[a], entries[b], entries[a+b])
                   for a in entries for b in entries
                   if a+b in entries and gcd(a, b) == 1)


@cache
def primitive(d, height):
    a, b, c = d
    count = 0
    for z in range(1, isqrt(height // c) + 1):
        for x in range(1, isqrt((c*z*z - 1) // a) + 1):
            rest = c*z*z - a*x*x
            y = isqrt(rest // b)
            if b*y*y == rest and gcd(x, y, z) == 1:
                count += 1
    return count


def inversion(y):
    w = prod(y)
    primes = [p for p in Y if p > 1 and w % p == 0
              and all(p % i for i in range(2, isqrt(p) + 1))]
    terms = {}
    for size in range(len(primes) + 1):
        for subset in combinations(primes, size):
            k = prod(subset)
            d = tuple(u**3 // gcd(u, k)**2 for u in y)
            for ell in range(1, isqrt(X) // k + 1):
                rest = ell
                while (common := gcd(rest, w)) > 1:
                    rest //= common
                if rest == 1:
                    terms[k, ell] = (-1)**size * primitive(d, X // (k*ell)**2)
    return {key: value for key, value in terms.items() if value}


def main():
    direct = direct_counts()
    checked = failures = 0
    for y in product(Y, repeat=3):
        if any(gcd(i, j) > 1 for i, j in combinations(y, 2)):
            continue
        terms = inversion(y)
        if sum(terms.values()) != direct[y]:
            raise AssertionError((y, terms, direct[y]))
        if y == (1, 1, 5) and terms != {(1, 1): 14, (5, 1): -8, (1, 5): 4, (5, 5): -2}:
            raise AssertionError(terms)
        checked += 1
        failures += sum(v for (_, ell), v in terms.items() if ell == 1) != direct[y]
    if (checked, failures) != (1075, 25):
        raise AssertionError((checked, failures))
    print(f"X={X}, {checked} matches, {failures} failures with L=1 only")
    print("y=(1,1,5), direct count", direct[1, 1, 5])


if __name__ == "__main__":
    main()
