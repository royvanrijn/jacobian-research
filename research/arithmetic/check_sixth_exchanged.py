#!/usr/bin/env python3
"""Finite integer checks of the exchanged sixth-moment identities.

Run with Python 3.12 from the repository root. No asymptotic estimate is tested.
"""
from functools import cache
from itertools import permutations, product
from math import factorial, gcd, prod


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


def check_shift_fibres(q, even):
    # Compare (C40) with the actual character sums on c*s = N (mod q).
    size = len(units(q))
    count = 0
    for h in divisors(q):
        if h == 1:
            continue
        for n, s, u in product(range(q), range(q), units(q)):
            coeff = [0] * size
            reduced = q // gcd(n, q)
            for c in units(q):
                if (c*s - n) % q == 0:
                    for conductor, chi in even:
                        if conductor == h:
                            coeff[-chi[c*u % q]] += 2 * len(units(reduced))
            g = gcd(s, q)
            if gcd(n, q) == g and reduced % h == 0:
                coeff[0] -= size * sum(
                    mu(h // d) * len(units(d)) for d in divisors(h)
                    for sign in (-1, 1) if (n*u - sign*s) % (g*d) == 0)
            check_zero(coeff, ("shift fibre", q, h, n, s, u))
            count += 1
    return count


def check_centered_transform():
    # Direct transform of the two signs minus the unit average.
    # Work in Z[X]/(X^c-1) with denominator 2*phi(c) cleared.
    count = 0
    for c in range(1, 13):
        size = len(units(c))
        for m0 in range(1, 2*c + 1):
            if gcd(m0, c) != 1:
                continue
            rows = []
            for x, y in product(range(c), repeat=2):
                v = m0*x*y
                rows.append((x, y, v, ramanujan(c)[v % c]))
            for i, j in product(range(1, c + 1), range(-c, 0)):
                coeff = [0] * c
                for x, y, v, mean in rows:
                    phase = i*x + j*y
                    coeff[(phase - v) % c] += size
                    coeff[(phase + v) % c] += size
                    coeff[phase % c] -= 2 * mean
                k, ell = gcd(i*j, c), gcd(i*j, m0)
                r, m, a = c // k, m0 // ell, i*j // (k*ell)
                if gcd(a, r*m) != 1 or gcd(k, ell) != 1:
                    raise AssertionError(("gcd split", c, m0, i, j))
                angle = k * a * pow(m, -1, r)
                for sign in (-1, 1):
                    coeff[sign*angle % c] -= size * c
                coeff[0] += 2*c*mu(r)*(size // len(units(r)))
                check_zero(coeff, ("centered transform", c, m0, i, j))
                count += 1
    return count


def check_projection():
    fibre_count = 0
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
        fibre_count += check_shift_fibres(q, even)
        for h, b in product(divisors(q), units(q)):
            coeff = [0] * size
            for conductor, chi in even:
                if conductor == h:
                    coeff[-chi[b]] += 2
            coeff[0] -= sum(mu(h // d) * len(units(d)) for d in divisors(h)
                            for sign in (-1, 1) if (b - sign) % d == 0)
            check_zero(coeff, ("even", q, h, b))
            count += 1
    return count, fibre_count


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


def check_reciprocity():
    # The unstripped phases of (C51), including repeated primes and both axes.
    count = 0
    for p, q in product(range(1, 25), repeat=2):
        g = gcd(p, q)
        m, r = p // g, q // g
        for i, j in product(range(-4, 5), repeat=2):
            a = i*j
            if (a*(m*pow(m, -1, r) + r*pow(r, -1, m) - 1)) % (r*m):
                raise AssertionError(("reciprocity", p, q, i, j))
            if ramanujan(q)[g*a % q]*len(units(r)) != (
                    ramanujan(r)[a % r]*len(units(q))):
                raise AssertionError(("mean", p, q, i, j))
            count += 1
    return count


def check_slots():
    # Closure on the six formal arguments, with negative labels for H/x.
    start = tuple(range(1, 7))
    seen = {start}
    todo = [start]
    while todo:
        t = todo.pop()
        a, b, x, z, d, e = t
        images = [(-d, -e, -z, -x, -a, -b)]
        for i in (0, 1, 2, 4):
            images.append(t[:i] + (t[i+1], t[i]) + t[i+2:])
        for image in images:
            if image not in seen:
                seen.add(image)
                todo.append(image)
    if len(seen) != 1440 or any(min(t) < 0 < max(t) for t in seen):
        raise AssertionError("slot group")
    return len(seen)


def check_unfolding():
    # Compare multiplicities of each final pair in (C56) after clearing q/(DE).
    count = 0
    for x, y, q in product(range(1, 33), repeat=3):
        value = sum(mu(ell) for ell in divisors(q) for d in divisors(q // ell)
                    if x % (ell*d) == 0 and y % (q // d) == 0)
        if value != int(x*y % q == 0):
            raise AssertionError(("unfolding", x, y, q))
        count += 1
    return count


def check_balanced_pairs():
    count = 0
    for s, beta in product(range(6, 601, 6), range(2)):
        y = 3*s**7 + 1 + beta*3*s**4 // 4
        q = (y-2*s*s)*(y+2*s*s)
        p = (y-s*s)*(y+s*s)
        k = 3*s**4
        if p-q != k or gcd(p, q) != 1 or (6*(q-1) - (3*beta-8)*k) % (6*k):
            raise AssertionError(("balanced pair", s, beta))
        count += 1
    return count


def check_slope_coordinates():
    # Test (C65) also when the denominator of the slope shares primes with s.
    count = 0
    for p, q in product(range(1, 25), repeat=2):
        g = gcd(p, q)
        m, n = p // g, q // g
        for a, b in product(range(1, 9), repeat=2):
            t = b*p - a*q
            if gcd(a, b) != 1 or t == 0:
                continue
            inv = pow(a, -1, b)
            h, error = divmod(q + inv*t, b)
            if error or gcd(h, t) != g or a*h - ((a*inv-1)//b)*t != p:
                raise AssertionError(("slope coordinates", p, q, a, b))
            ell, s = h // g, t // g
            phase = s*pow(m, -1, n) + n*pow(ell, -1, abs(s)) - b
            if phase % (n*s):
                raise AssertionError(("slope phase", p, q, a, b))
            count += 1
    return count


def check_middle_rows():
    # (C69) after removing powers of i and the common exponential phase.
    orders = list(permutations(range(3)))
    signs = [prod(1 if i < j else -1 for i, j in
                  ((p[0], p[1]), (p[0], p[2]), (p[1], p[2]))) for p in orders]
    count = 0
    for x, y, z in product(range(-4, 5), repeat=3):
        det = sum(sign*prod(v**r for v, r in zip((x, y, z), p))
                  for sign, p in zip(signs, orders))
        if det != (y-x)*(z-x)*(z-y):
            raise AssertionError(("translated determinant", x, y, z))
        count += 1
    # Integrate the expanded square on the ordered trace simplex, scaled by 9!.
    mass = sum(a*b*prod(factorial(i+j) for i, j in zip(p, q))
               for a, p in zip(signs, orders) for b, q in zip(signs, orders))
    if mass != 4*factorial(3):
        raise AssertionError(("trace below one", mass))
    return count, mass // (4*factorial(3))


if __name__ == "__main__":
    print("Eisenstein identities", check_divisors())
    projections, fibres = check_projection()
    print("Even exact-conductor projector", projections)
    print("Projected shift fibres", fibres)
    print("Centered double transform", check_centered_transform())
    print("Transfer", check_transfer())
    print("Finite Fourier transform", check_fourier())
    print("Reciprocity and mean reduction", check_reciprocity())
    print("Formal slot substitutions", check_slots())
    print("Unrestricted divisor multiplicities", check_unfolding())
    print("Balanced pairs", check_balanced_pairs())
    print("Rational slope coordinates", check_slope_coordinates())
    rows, mass = check_middle_rows()
    print("Local determinants", rows)
    print("Normalized mass below trace one", mass)
