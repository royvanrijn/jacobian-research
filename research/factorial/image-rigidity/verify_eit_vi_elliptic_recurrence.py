"""Verify Paper VI, Proposition 7.2, by degree-preserving reduction mod 101."""

import json
from itertools import zip_longest


PRIME = 101
MAX_INDEX = 100


def trim(coefficients):
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def add_scaled_pair(target, source, scalar, shift=0):
    result = []
    for left, right in zip(target, source):
        summand = [0] * shift + [scalar * coefficient for coefficient in right]
        result.append(trim([a + b for a, b in zip_longest(left, summand, fillvalue=0)]))
    return tuple(result)


def recurrence_pairs():
    pairs = [([1], []), ([1], [-2])]
    for k in range(MAX_INDEX - 1):
        pair = add_scaled_pair(([], []), pairs[k + 1], 2)
        pair = add_scaled_pair(pair, pairs[k], 3)
        pair = add_scaled_pair(pair, pairs[k], -6 * (2 * k + 1), 1)
        if k >= 1:
            pair = add_scaled_pair(pair, pairs[k - 1], 4 * k, 1)
        if k >= 2:
            pair = add_scaled_pair(pair, pairs[k - 2], -36 * k * (k - 1), 2)
        pairs.append(pair)
    return pairs


def remainder_mod_prime(dividend, divisor):
    remainder = dividend.copy()
    inverse = pow(divisor[-1], -1, PRIME)
    while remainder and len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        scale = remainder[-1] * inverse % PRIME
        for i, coefficient in enumerate(divisor):
            remainder[shift + i] = (remainder[shift + i] - scale * coefficient) % PRIME
        trim(remainder)
    return remainder


def gcd_degree_mod_prime(pair):
    left, right = (trim([coefficient % PRIME for coefficient in poly]) for poly in pair)
    while right:
        left, right = right, remainder_mod_prime(left, right)
    return len(left) - 1


def main():
    pairs = recurrence_pairs()
    for index, pair in enumerate(pairs):
        # A nonconstant primitive common divisor over Z[t] would preserve its
        # degree modulo PRIME if either coordinate preserves its degree.
        if not any(poly and poly[-1] % PRIME for poly in pair):
            raise AssertionError(f"Both coordinates lose degree at index {index}")
        if gcd_degree_mod_prime(pair) != 0:
            raise AssertionError(f"Reduction does not certify coprimality at index {index}")

    print(json.dumps({
        "first_index": 0,
        "last_index": MAX_INDEX,
        "prime": PRIME,
        "coprime_pairs_over_Q": len(pairs),
        "maximum_coordinate_degree": max(len(poly) - 1 for pair in pairs for poly in pair),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
