#!/usr/bin/env python3
"""Check (8c)'s Selberg main coefficient and the convolution (8d).

Use Python 3.10+ without optimisation. The five coordinates are prime
ideal exponents. Two primes have equal norm, one has residue degree two.
The tests involve neither prime-spin data nor limiting estimates.
"""
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod

NORMS = (2, 3, 3, 5, 49)
ONE = (0,) * len(NORMS)


@cache
def norm(a):
    return prod(p**e for p, e in zip(NORMS, a))


@cache
def divisors(a):
    return list(product(*(range(e + 1) for e in a)))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def quotient(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mu(a):
    return 0 if max(a) > 1 else (-1)**sum(a)


def convolution(u, v):
    """Compare separately the coefficients of each formal log prime norm."""
    count = 0
    for a in product(range(5), range(4), range(3), range(3), range(2)):
        if norm(a) <= v:
            continue
        mobius_sum = sum(mu(d) for d in divisors(a) if norm(d) <= u)
        for i, exponent in enumerate(a):
            # For a prime power Lambda has coefficient one, even at exponent > 1.
            left = int(0 < exponent == sum(a)) - mobius_sum * exponent
            right = 0
            for power in range(1, exponent + 1):
                e = tuple(power * int(i == j) for j in range(len(a)))
                factors = divisors(quotient(a, e))
                if norm(e) > v:
                    right += sum(mu(d) for d in factors if norm(d) > u)
                else:
                    right -= sum(mu(d) for d in factors
                                 if norm(d) <= u < norm(d) * norm(e))
            assert left == right, (a, u, v, i, left, right)
        count += 1
    return count


def selberg(z):
    ideals = [a for a in product((0, 1), repeat=len(NORMS)) if norm(a) <= z]
    inverse_phi = {a: Fraction(1, prod(p - 1 for p, e in zip(NORMS, a) if e))
                   for a in ideals}
    g = sum(inverse_phi.values())
    weights = {d: norm(d) * sum(mu(quotient(a, d)) * mu(a) * inverse_phi[a]
                                for a in ideals if divides(d, a)) / g
               for d in ideals}
    assert weights[ONE] == 1
    assert all(abs(w) <= norm(d) for d, w in weights.items())
    assert sum(weights[d] * weights[e] / norm(tuple(map(max, d, e)))
               for d in ideals for e in ideals) == 1 / g


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = sum(convolution(u, v) for u in [1, 2, 3, 4, 7, 9, 10, 30, 49]
                for v in [1, 3, 5, 8, 13, 39, 49, 82] if u <= v)
    assert cases == 15263
    cutoffs = [1, 2, 3, 5, 7, 9, 51, 100, 10000]
    for cutoff in cutoffs:
        selberg(cutoff)
    print(f"{cases} ideal and cutoff triples, {len(cutoffs)} Selberg squares")
