#!/usr/bin/env python3
"""Exact finite checks for the Family 385 deductions, using only Python integers."""

from fractions import Fraction as Q
from math import gcd, isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prime_products(limit):
    """Use trial division to get all primes with p^4 <= limit."""
    primes = []
    for p in range(2, isqrt(isqrt(limit)) + 1):
        if all(p % q for q in primes if q * q <= p):
            primes.append(p)

    def visit(value, start):
        yield value
        for i in range(start, len(primes)):
            p = primes[i]
            n = value * p**4
            if n > limit:
                break
            while n <= limit:
                yield from visit(n, i + 1)
                n *= p

    return list(visit(1, 0))


def power_products(limit):
    """Take all products of fourth, fifth, sixth and seventh powers."""
    values = {1}
    for exponent in (7, 6, 5, 4):
        products = set()
        for v in values:
            base = 1
            while (n := v * base**exponent) <= limit:
                products.add(n)
                base += 1
        values = products
    return values


def sums(values):
    ordered = sorted(values)
    count = primitive = 0
    for i, a in enumerate(ordered):
        if 2 * a > ordered[-1]:
            break
        for j in range(i, len(ordered)):
            b = ordered[j]
            if a + b > ordered[-1]:
                break
            if a + b in values:
                count += 1
                primitive += gcd(a, b) == 1
    return count, primitive


def check_sums():
    require(sums({1, 16, 17, 32}) == (2, 1), "primitive or diagonal pair lost")
    limit = 2**42 - 1
    first = prime_products(limit)
    second = power_products(limit)
    require(len(first) == len(second) == 9325 and set(first) == second, "generators disagree")
    require(1 in second and 2**41 in second and 2**42 not in second, "endpoint error")
    count, primitive = sums(second)
    require((count, primitive) == (33077, 0), "unexpected 4-full sums")
    print(f"c < 2^42: {len(second)} values, {count} unordered sums, {primitive} primitive")


def small_log(x):
    """Lower and upper bounds via 40 terms of 2 atanh((x-1)/(x+1))."""
    require(1 <= x <= 2, "log argument outside [1,2]")
    u = (x - 1) / (x + 1)
    lo = 2 * sum(u**j / j for j in range(1, 81, 2))
    return lo, lo + 2 * u**81 / (81 * (1 - u**2))


def log_bounds(x):
    x = Q(x)
    require(x >= 1, "log argument below one")
    k = (x.numerator // x.denominator).bit_length() - 1
    lo, hi = small_log(x / 2**k)
    a, b = small_log(Q(2))
    return lo + k * a, hi + k * b


def check_summand():
    j = Q("0.54638")
    left, right = Q("0.853"), Q("0.854")

    def numerator(t):
        return 1 - 2 * j * t - (2 * j - 1) * t**2

    require(numerator(left) > 0 > numerator(right), "wrong critical interval")
    upper = log_bounds(1 + right)[1] - j * log_bounds(1 + left**2)[0]
    lower = (j - Q(1, 2)) * log_bounds(8 * 10**21)[0] - Q("2.020")
    require(upper < Q("0.3189") < Q("0.3191") < lower, "no separation")
    print("summand comparison: f < 0.3189 < 0.3191 < lower bound")


def check_center():
    # Bound sqrt(5/2) above and sqrt(3) below, by integer square roots.
    scale = 10**16
    chi_lo = Q(5, 3) - Q(isqrt(5 * scale**2 // 2) + 1, scale)
    a_lo = 2 - Q(19 * scale, 6 * isqrt(3 * scale**2))
    require(min(chi_lo, a_lo) > 0, "positive exponents required")
    require(chi_lo * log_bounds(254 * 10**37)[0] > log_bounds(2345)[1], "center")
    require(a_lo * Q("6.09") * log_bounds(3080845)[0] > Q("15.625"), "kernel")
    print("progression comparisons: N < 254*10^37, s <= 3080844")


def check_lattice_examples():
    """Exercise all three (delta,rho) cases and a nontrivial cube in the basis 1, theta."""
    from itertools import combinations, product
    from functools import reduce

    # N, s, h, delta, rho, D, E, a, simple prime in lower test
    for n, s, h, d, rho, D, E, a, p in (
        (49, 1, 7, 1, 2, 5, 1, 1, 3),
        (675, 3, 15, 2, 1, 13, 1, 1, 337),
        (12167, 23, 23, 2, 2, 39, 1, 2, 7),
        (1431125, 5, 535, 1, 2, 3, 43, 1, 357781),
    ):
        b, c = d - 1, (s + d - 1) // d**2  # theta^2 = b theta - c

        def mul(x, y):
            i, j = x
            k, l = y
            return i*k - c*j*l, i*l + j*k + b*j*l

        def conjugate(x):
            return x[0] + b*x[1], -x[1]

        def norm(x):
            return mul(x, conjugate(x))[0]

        def divide(x, k):
            require(all(t % k == 0 for t in x), "nonintegral coordinates")
            return x[0] // k, x[1] // k

        def index(gens):
            return gcd(*(i*l - j*k for (i, j), (k, l) in combinations(gens, 2)))

        def ideal_product(*ideals):
            return sorted({reduce(mul, terms) for terms in product(*ideals)})

        alpha = ((1 - b*h) // d, h)
        m = norm(alpha)
        require(n == s*h*h and h % s == 0 and n % 2, "center")
        require(d*d*m == n+1 and m == rho*D**2*E**3, "upper test")
        ring = [(1, 0), (0, 1)]
        R = ideal_product(ring, [(rho, 0), alpha])
        w = D*E
        L = ideal_product(ring, [(D, 0), alpha], [(E, 0), alpha])
        require(index(R) == rho and index(L) == w, "ideal index")
        # d^2 Nm(i+j theta) = (d*i+b*j)^2 + s*j^2.
        bound = isqrt(d*d*w*a)
        z = min((x for x in product(range(-bound, bound+1), repeat=2)
                 if x != (0, 0) and index([*L, x]) == w), key=norm)
        require(norm(z) == w*a and 3*d*d*a*a <= 4*s, "shortest vector")
        J = [divide(mul(z, conjugate(x)), w) for x in L]
        U = ideal_product(list(map(conjugate, R)), J, J, J)
        bar_J = list(map(conjugate, J))
        V = ideal_product(R, bar_J, bar_J)
        u = divide(mul(mul(z, mul(z, z)), conjugate(alpha)), m // rho)
        v = divide(mul(conjugate(mul(z, z)), alpha), w**2)
        require(index(J) == a, "auxiliary ideal")
        for lattice, vector, size in ((U, u, rho*a**3), (V, v, rho*a**2)):
            require(index(lattice) == index([*lattice, vector]) == size, "membership")
        gamma = divide(mul(mul(u, u), mul(v, mul(v, v))), rho**2*a**6)
        require(gamma == alpha and norm(u) == rho*a**3*D and norm(v) == rho*a*a*E,
                "reconstruction")
        lower = (n - 1) // d
        require(all(p % q for q in range(2, isqrt(p) + 1))
                and lower % p == 0 and lower % (p*p) != 0, "lower test")
    print("lattice examples: 49, 675, 12167, 1431125 reconstructed, all fail the lower test")


if __name__ == "__main__":
    check_summand()
    check_center()
    check_sums()
    check_lattice_examples()
