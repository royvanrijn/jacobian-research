#!/usr/bin/env python3
"""Exact finite checks for the Family 385 deductions, using only Python integers."""

from fractions import Fraction as Q
from itertools import combinations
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


def lattice_centers(s, height):
    """Odd powerful centers with a powerful upper odd part at fixed squarefree s."""
    d = 1 if s % 4 == 1 else 2
    b, c = d - 1, (s + d - 1) // d**2  # theta^2 = b theta - c
    ring = [(1, 0), (0, 1)]

    def mul(z, w):
        i, j = z
        k, l = w
        return i*k - c*j*l, i*l + j*k + b*j*l

    def norm(z):
        i, j = z
        return i*i + b*i*j + c*j*j

    def bar(gens):
        return [(i + b*j, -j) for i, j in gens]

    def times(left, right):
        return list({mul(z, w) for z in left for w in right})

    def index(gens):
        return gcd(*(i*l - j*k for (i, j), (k, l) in combinations(gens, 2)))

    def admissible(gens, size):
        if index(times(gens, ring)) != size or index(gens) != size:
            return False
        pair = times(gens, bar(gens))
        return index(pair) == size**2 and all(i % size == j % size == 0 for i, j in pair)

    def points(gens, scale, bound):
        """Use a triangular basis (step,0),(u,v) to enumerate normalized norm <= bound."""
        require(index(gens) == scale, "lattice index")
        u = v = 0
        for x, y in gens:
            if y == 0:
                continue
            w = gcd(v, y)
            if v == 0:
                u = x if y > 0 else -x
            else:
                # k*y + ((w-k*y)/v)*v = w. The lattice contains (scale,0).
                k = pow(y // w, -1, v // w)
                u = (k*x + u*((w - k*y) // v)) % scale
            v = w
        step = scale // v
        require(step*v == scale == index([*gens, (step, 0), (u, v)]), "basis")
        # d^2 Nm(x+y theta) = (d*x+b*y)^2 + s*y^2.
        budget = d*d*scale*bound
        rows = isqrt(budget // s) // v
        for j in range(-rows, rows + 1):
            y = j*v
            radius = isqrt(budget - s*y*y)
            low = -((radius + b*y) // d)
            high = (radius - b*y) // d
            for x in range(low + (j*u - low) % step, high + 1, step):
                if x or y:
                    q, r = divmod(norm((x, y)), scale)
                    require(r == 0 and 1 <= q <= bound, "normalized norm")
                    yield (x, y), q

    for R in [ring, [(2, 0), (0, 1)], [(2, 0), (1, 1)], [(1, 0), (0, 2)]]:
        rho = index(R)
        if not admissible(R, rho):
            continue
        limit = (height + 1) // (rho*d*d)
        for a in range(1, isqrt(4*s // (3*d*d)) + 1):
            for x in range(-a, a + 1):
                J = [(a, 0), (x, 1)]
                if abs(2*x + b) > a or not admissible(J, a):
                    continue
                square = times(J, J)
                U = times(bar(R), times(square, J))
                V = times(R, bar(square))
                den = rho**2 * a**6
                us = sorted((q, mul(u, u)) for u, q in points(U, rho*a**3, isqrt(limit)))
                for v, r in points(V, rho*a*a, cube_root(limit)):
                    cube = mul(v, mul(v, v))
                    for q, u2 in us:
                        if q*q*r**3 > limit:
                            break
                        i, j = mul(u2, cube)
                        require(i % den == j % den == 0, "nonintegral reconstruction")
                        if d*i + b*j != den:
                            continue
                        h = j // den
                        n = s*h*h
                        if not h % 2 or h % s or n <= 1:
                            continue
                        require(n + 1 == d*d*rho*q*q*r**3 and n <= height, "norm identity")
                        if (rho == 2) == (((n + 1) // d**2) % 4 == 2):
                            yield n


def cube_root(n):
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    return lo


def check_lattices():
    height = 2_000_000
    powerful = {a*a*b**3 for b in range(1, cube_root(height + 1) + 1)
                for a in range(1, isqrt((height + 1) // b**3) + 1)}
    direct = {n for n in powerful if 1 < n <= height and n % 2
              and (n + 1) // (2 if n % 4 == 1 else 1) in powerful}
    found = {n for s in range(1, cube_root(height) + 1, 2)
             if all(s % (k*k) for k in range(2, isqrt(s) + 1))
             for n in lattice_centers(s, height)}
    require(found == direct == {49, 675, 1681, 12167, 57121, 1431125, 1940449}, "upper test")
    require(all((n - 1) // (2 if n % 4 == 3 else 1) not in powerful for n in found), "lower test")
    print(f"odd N <= {height}: direct and lattice upper tests agree on {sorted(found)}, 0 pass both")


if __name__ == "__main__":
    check_summand()
    check_center()
    check_sums()
    check_lattices()
