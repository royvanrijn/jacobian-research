#!/usr/bin/env python3
"""Replay the integral-resultant degree sieve for bounded axis offsets."""

import argparse
from itertools import combinations
from math import factorial, prod

from flint import fmpz_mat, fmpz_poly
from sympy import nextprime

from verify_sfc_homogeneous_trinomial_axis_degrees import restrict_to_first_zero


RESULTANT_DEGREE_PER_OFFSET = 18
ERROR_POWER = 47


def count_vectors(order):
    for i in range(order + 1):
        for j in range(order - i + 1):
            powers = (i, j, order - i - j)
            yield powers, factorial(order) // prod(factorial(k) for k in powers)


MOMENT_TERMS = {order: tuple(count_vectors(order)) for order in (1, 2, 3)}


def cutoff(max_offset):
    """First sufficient even cutoff above the decreasing-ratio bound."""
    lower = 36 * max_offset
    upper = 64 * (max_offset + 1) * (8 + max_offset.bit_length())
    exponent = RESULTANT_DEGREE_PER_OFFSET * max_offset
    while lower < upper:
        middle = (lower + upper) // 2
        if 2 ** middle > 2 ** ERROR_POWER * (6 * middle + 3) ** exponent:
            upper = middle
        else:
            lower = middle + 1
    return 2 * upper


def polynomial_rows(offsets, opposite_third):
    """Strip the common minimum-offset coefficient and clear denominators."""
    degree = fmpz_poly([0, 1])
    minimum, maximum = min(offsets), max(offsets)
    rows = []
    for order in (1, 2, 3):
        start = order * minimum
        length = order * (maximum - minimum)
        suffix = [fmpz_poly([1])]
        for offset in range(length - 1, -1, -1):
            suffix.append(suffix[-1] * (order * degree - start - offset))
        factorial_ratios = [1]
        for offset in range(start + 1, start + length + 1):
            factorial_ratios.append(factorial_ratios[-1] * offset)
        row = {}
        for powers, multinomial in MOMENT_TERMS[order]:
            if opposite_third and 0 < powers[2] < order:
                continue
            offset = sum(u * k for u, k in zip(offsets, powers)) - start
            row[powers] = suffix[length - offset] * (multinomial * factorial_ratios[offset])
        rows.append(row)
    return rows


def remainders(quadratic, cubic):
    """Return the coefficients of C² times the cubic remainder."""
    a, b, c = quadratic
    d, e, f, g = cubic
    return c**2 * d + a*b*g - a*c*f, c**2 * e - b*c*f + (b**2 - a*c)*g


def norm(quadratic, cubic):
    a, b, c = quadratic
    s, t = remainders(quadratic, cubic)
    return c*s**2 - b*s*t + a*t**2


def decoupled_integer_roots(offsets, opposite_third):
    rows = polynomial_rows(offsets, opposite_third)
    quadratic, cubic = restrict_to_first_zero(rows)
    c = quadratic[2]
    first = rows[0][(1, 0, 0)]
    result, remainder = divmod(norm(quadratic, cubic), c**2 * first**6)
    maximum_degree = RESULTANT_DEGREE_PER_OFFSET * (max(offsets) - min(offsets))
    if remainder or not result or result.degree() > maximum_degree:
        raise ArithmeticError("Incorrect cleared decoupled resultant.")
    return {int(root) for root, _ in result.roots() if root >= max(offsets)}


def ordinary_rows(degree, offsets, opposite_third, factorial_value, *, modulus=None):
    columns = ordinary_columns(degree, offsets, opposite_third)
    rows = []
    for order in (1, 2, 3):
        row = {}
        for powers, multinomial in MOMENT_TERMS[order]:
            offset = sum(u * k for u, k in zip(columns, powers))
            value = multinomial * factorial_value(offset) * factorial_value(order * degree - offset)
            row[powers] = value if modulus is None else value % modulus
        rows.append(row)
    return rows


def ordinary_columns(degree, offsets, opposite_third):
    return (*offsets[:2], degree - offsets[2]) if opposite_third else offsets


def modular_factorials(prime, limit):
    values = [1]
    for i in range(1, limit + 1):
        values.append(values[-1] * i % prime)
    return values


def ordinary_nonzero(degree, offsets, opposite_third, prime, modular_values):
    if 3 * degree < len(modular_values):
        rows = ordinary_rows(degree, offsets, opposite_third, modular_values.__getitem__, modulus=prime)
        if all(rows[0].values()):
            quadratic, cubic = restrict_to_first_zero(rows)
            if quadratic[2] % prime and norm(quadratic, cubic) % prime:
                return True
    rows = ordinary_rows(degree, offsets, opposite_third, factorial)
    quadratic, cubic = (list(reversed(form)) for form in restrict_to_first_zero(rows))
    matrix = [[0] * i + quadratic + [0] * (2 - i) for i in range(3)]
    matrix.extend([0] * i + cubic + [0] * (1 - i) for i in range(2))
    return fmpz_mat(matrix).det() != 0


def verify_box(maximum):
    primes_limit = 3 * cutoff(maximum)
    prime = int(nextprime(primes_limit))
    modular_values = modular_factorials(prime, primes_limit)
    profiles = 0
    checks = 0
    large_roots = 0
    for opposite_third in (False, True):
        for pair in combinations(range(maximum + 1), 2):
            third_offsets = range(maximum + 1) if opposite_third else range(pair[-1] + 1, maximum + 1)
            for third in third_offsets:
                offsets = (*pair, third)
                profiles += 1
                roots = decoupled_integer_roots(offsets, opposite_third)
                if opposite_third:
                    guarantee = cutoff(max(offsets))
                    large_roots += sum(degree >= guarantee for degree in roots)
                    candidates = roots.union(range(max(offsets), guarantee))
                else:
                    candidates = roots
                for degree in sorted(candidates):
                    if len(set(ordinary_columns(degree, offsets, opposite_third))) != 3:
                        continue
                    if not ordinary_nonzero(degree, offsets, opposite_third, prime, modular_values):
                        raise ArithmeticError(f"Common zero at {(degree, offsets, opposite_third)}.")
                    checks += 1
    print(f"Offsets through {maximum}: {profiles} profiles, {checks} exact ordinary tests, "
          f"{large_roots} mixed decoupled integer roots at or above their cutoff.")
    print("Every degree in this offset family has a nonzero initial moment in every coefficient direction.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-offset", type=int, default=4)
    args = parser.parse_args()
    if args.max_offset < 1:
        parser.error("At least one positive offset is needed.")
    verify_box(args.max_offset)


if __name__ == "__main__":
    main()
