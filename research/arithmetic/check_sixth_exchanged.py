#!/usr/bin/env python3
"""Finite integer checks of the exchanged sixth-moment identities.

Run with Python 3.12 from the repository root. No asymptotic estimate is tested.
"""
from functools import cache
from itertools import product
from math import gcd, prod


@cache
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@cache
def mu(n):
    return 1 if n == 1 else -sum(mu(d) for d in divisors(n) if d < n)


@cache
def units(c):
    return tuple(x for x in range(c) if gcd(x, c) == 1)


@cache
def ramanujan(c):
    return tuple(sum(d * mu(c // d) for d in divisors(gcd(c, j)))
                 for j in range(c))


def check_zero(coeff, case):
    # For P with these coefficients, compute sum_{a unit} |P(e(a/c))|^2.
    r = ramanujan(len(coeff))
    if sum(x * y * r[i - j] for i, x in enumerate(coeff)
           for j, y in enumerate(coeff)) != 0:
        raise AssertionError(case)


def d3(n):
    return sum(len(divisors(n // d)) for d in divisors(n))


def check_divisors():
    count = 0
    for v, f in product(range(1, 65), repeat=2):
        # The local coefficient is sum_{i<=a, j<=b} (1+i+j).
        expected = sum(len(divisors(i * j)) for i in divisors(v)
                       for j in divisors(f))
        actual = sum(mu(d) * d3(v // d) * d3(f // d)
                     for d in divisors(gcd(v, f)))
        if expected != actual:
            raise AssertionError(("Eisenstein", v, f))
        count += 1
    return count


def check_projection():
    # Direct-product generators and their orders for the indicated unit groups.
    bases = {5: [(2, 4)], 8: [(3, 2), (5, 2)], 9: [(2, 6)],
             12: [(5, 2), (7, 2)], 15: [(2, 4), (11, 2)]}
    count = 0
    for q, basis in bases.items():
        size = len(units(q))
        coords = {prod(b**i for (b, _), i in zip(basis, x)) % q: x
                  for x in product(*(range(d) for _, d in basis))}
        if set(coords) != set(units(q)) or prod(d for _, d in basis) != size:
            raise AssertionError(("generators", q))
        even = []
        for y in coords.values():
            chi = {a: sum(i * j * (size // d)
                          for i, j, (_, d) in zip(x, y, basis)) % size
                   for a, x in coords.items()}
            if chi[q - 1] == 0:
                h = min(d for d in divisors(q)
                        if all(chi[a] == 0 for a in chi if (a - 1) % d == 0))
                even.append((h, chi))
        for h, b in product(divisors(q), units(q)):
            coeff = [0] * size
            for conductor, chi in even:
                if conductor == h:
                    coeff[-chi[b]] += 2
            coeff[0] -= sum(mu(h // d) * len(units(d)) for d in divisors(h)
                            for sign in (-1, 1) if (b - sign) % d == 0)
            check_zero(coeff, ("even", q, h, b))
            count += 1
    return count


def check_transfer():
    count = 0
    for c in range(1, 19):
        for q, m, n in product(units(c), range(c), range(c)):
            coeff = [0] * c
            for x in units(c):
                coeff[(q*x + m*n*pow(x, -1, c)) % c] += 1
            s = gcd(m, c)
            reduced = c // s
            if gcd(s, reduced) == 1:
                a = q * pow(s, -1, reduced) * (m // s)
                for x in units(reduced):
                    coeff[s * ((a*x + n*pow(x, -1, reduced)) % reduced)] -= mu(s)
            check_zero(coeff, ("transfer", c, q, m, n))
            count += 1
    return count


def check_fourier():
    count = 0
    for c in (*range(1, 11), 12):
        for q, v, sign in product(units(c), range(1, c + 1), (-1, 1)):
            phases = [(m, n, q*x + sign*v*m*n*pow(x, -1, c))
                      for x, m, n in product(units(c), range(c), range(c))]
            g = gcd(v, c)
            inv = pow(v // g, -1, c // g)
            for k, l in product(range(c), repeat=2):
                coeff = [0] * c
                for m, n, phase in phases:
                    coeff[(phase + k*m + l*n) % c] += 1
                if k % g == l % g == 0:
                    arg = q - sign*g*inv*(k // g)*(l // g)
                    coeff[0] -= c * g * ramanujan(c)[arg % c]
                check_zero(coeff, ("Fourier", c, q, v, sign, k, l))
                count += 1
    return count


if __name__ == "__main__":
    print("Eisenstein identities", check_divisors())
    print("Even exact-conductor projector", check_projection())
    print("Transfer", check_transfer())
    print("Finite Fourier transform", check_fourier())
