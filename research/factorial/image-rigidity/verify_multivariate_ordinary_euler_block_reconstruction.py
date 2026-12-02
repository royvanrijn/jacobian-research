"""Replay the literal ordinary profile trades with sparse exact rate counts."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import lcm, prod


def nonzero(counter):
    return {value: coefficient for value, coefficient in counter.items() if coefficient}


def rate_signature(rows, order):
    """Sparse product exponents for the difference after dividing by 1-t."""
    signature = defaultdict(int)
    for (base, scale), coefficient in rows.items():
        for offset in range(1, order + 1):
            signature[scale * (order * base + offset)] += coefficient
    return nonzero(signature)


def moment_ratio(signature, scale, k=1):
    return prod(
        Fraction(value, value + k * scale)**coefficient
        for value, coefficient in signature.items()
    )


def check_terminal_fifteen():
    terminal = 15
    lower_order = terminal - 1
    a, b = 1, 2
    p = range(terminal * a + 1, terminal * (a + 1) + 1)
    q = range(terminal * b + 1, terminal * (b + 1) + 1)
    replacements = {(b, u): 1 for u in p} | {(a, v): -1 for v in q}
    scale = lcm(*p, *q)

    upper = rate_signature(replacements, terminal)
    lower = rate_signature(replacements, lower_order)
    assert not upper
    assert sum(lower.values()) == 0
    assert Fraction(sum(x * multiplicity for x, multiplicity in lower.items()), scale) == (
        -Fraction(terminal * lower_order * (b - a), 2 * scale)
    )
    assert moment_ratio(lower, scale) < 1
    return scale, len(lower)


def monoid_determinant(matrix):
    """The integer labeling a monomial multiplies under products."""
    result = defaultdict(int)
    for permutation in permutations(range(len(matrix))):
        inversions = sum(
            permutation[i] > permutation[j]
            for j in range(len(permutation))
            for i in range(j)
        )
        terms = {1: (-1)**inversions}
        for row, column in enumerate(permutation):
            next_terms = defaultdict(int)
            for x, a in terms.items():
                for y in matrix[row][column]:
                    next_terms[x * y] += a
            terms = next_terms
        for value, coefficient in terms.items():
            result[value] += coefficient
    return nonzero(result)


def check_adjacent_full_link_trade():
    orders = (2, 3, 4)
    primes = (17, 19, 23)
    modulus = prod(primes)
    bases = []
    for i, order in enumerate(orders):
        residues = []
        for j, prime in enumerate(primes):
            if i == j:
                residues.append(-pow(order, -1, prime) % prime)
            else:
                excluded = {
                    -offset * pow(other_order, -1, prime) % prime
                    for other_order in orders
                    for offset in range(1, other_order + 1)
                }
                residues.append(next(r for r in range(prime) if r not in excluded))
        base = sum(
            r * (modulus // p) * pow(modulus // p, -1, p)
            for p, r in zip(primes, residues)
        ) % modulus
        bases.append(base + (i + 1) * modulus)

    matrix = [
        [list(range(order * base + 1, order * base + order + 1)) for base in bases]
        for order in orders
    ]
    determinant = monoid_determinant(matrix)
    diagonal_marker = prod(order * base + 1 for order, base in zip(orders, bases))
    assert {x: c for x, c in determinant.items() if x % modulus == 0} == {
        diagonal_marker: 1
    }

    replacements = {}
    for i, base in enumerate(bases):
        minor = [[entry for j, entry in enumerate(row) if i != j] for row in matrix[1:]]
        for x, coefficient in monoid_determinant(minor).items():
            replacements[base, x] = (-1)**i * coefficient

    for order in orders[1:]:
        assert not rate_signature(replacements, order)
    target = rate_signature(replacements, orders[0])
    assert target == determinant
    scale = lcm(*(x for _, x in replacements))
    assert moment_ratio(target, scale) != 1
    return bases, sum(abs(coefficient) for coefficient in replacements.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this checker without Python's optimization flag.")
    scale, support_size = check_terminal_fifteen()
    print(f"Terminal 15: upper laws agree, lower first moments differ, L={scale}.")
    print(f"The common-rate difference has {support_size} distinct rates.")
    bases, rows = check_adjacent_full_link_trade()
    print(f"Cofactor trade: orders 3 and 4 agree, order 2 differs, bases={bases}, rows={rows}.")
