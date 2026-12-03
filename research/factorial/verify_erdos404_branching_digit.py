#!/usr/bin/env python3
"""Replay the spare-factorial digit construction on both prime-257 parity banks."""

from collections import Counter
from fractions import Fraction

P = 257


def factorial_weights(boundary, modulus):
    weights = [1]
    for offset in range(1, P):
        weights.append(weights[-1] * (boundary - P + offset) % modulus)
    return weights


def reconstructible_prefixes(weights, modulus):
    """Bit x records the existence of a subset with sum x modulo modulus."""
    limit = (1 << modulus) - 1
    byte_count = (modulus + 7) // 8
    residues = 1
    prefixes = []
    for weight in weights:
        prefixes.append(residues.to_bytes(byte_count, "little"))
        residues |= ((residues << weight) & limit) | (residues >> (modulus - weight))
    assert residues == limit
    return prefixes


def coarse_representatives(guard, spare):
    # The spare is a unit, so there is one cycle modulo the guard.
    cycle = [(-i * spare) % guard for i in range(guard)]
    assert len(set(cycle)) == guard
    wanted = list(range(1, P)) * (guard // P)
    missing = guard - len(wanted)
    if missing == 1:
        wanted.append(spare % P)
    else:
        wanted.extend([1] * (missing - 2))
        remaining = (spare - sum(wanted)) % P
        first = 2 if remaining == 1 else 1
        wanted.extend([first, (remaining - first) % P])

    digits = [0] * guard
    digit = 0
    for b, c in zip(cycle, wanted, strict=True):
        successor = (b - spare) % guard
        old_promoted = (successor - b + spare) // guard
        digits[b] = digit
        digit = (digit + c - old_promoted) % P
    assert digit == 0
    return [b + guard * digits[b] for b in range(guard)]


def replay(parity, depth):
    guard = P**depth
    modulus = guard * P
    offsets = list(range(parity, P, 2))[38:]
    spare_offset = list(range(1 - parity, P, 2))[38]
    weights = factorial_weights(0, modulus)
    pool = [weights[i] for i in offsets]
    prefixes = reconstructible_prefixes(pool, modulus)
    targets = coarse_representatives(guard, weights[spare_offset])

    # Reuse the same selected physical masks at the first divisible boundary
    # and at a higher-valuation boundary, with their actual extra digit.
    boundaries = (P**3, P**5)
    physical_weights = [
        factorial_weights(boundary, modulus * P) for boundary in boundaries
    ]
    values = [[0] * guard for _ in boundaries]
    for b, target in enumerate(targets):
        remainder = target
        for offset, weight, source in zip(
            reversed(offsets), reversed(pool), reversed(prefixes), strict=True
        ):
            if not (source[remainder >> 3] >> (remainder & 7)) & 1:
                remainder = (remainder - weight) % modulus
                for vector, actual in zip(values, physical_weights, strict=True):
                    vector[b] += actual[offset]
        assert remainder == 0

    for boundary, vector, actual in zip(boundaries, values, physical_weights, strict=True):
        spare = actual[spare_offset]
        assert all(value % modulus == target for value, target in zip(vector, targets))
        counts = Counter()
        for b in range(guard):
            raw = vector[(b - spare) % guard] - vector[b] + spare
            promoted, remainder = divmod(raw, guard)
            assert remainder == 0
            counts[promoted % P] += 1
        assert counts[0] == 0
        assert min(counts[digit] for digit in range(1, P)) >= guard // P
        print(f"v_p(N)={3 if boundary == P**3 else 5}, parity={parity}, "
              f"guard=p^{depth}: {guard} unit promoted shifts")


if __name__ == "__main__":
    harmonic_bound = 1 + 2 * sum(Fraction(1, 2 * k - 1) for k in range(1, 129))
    assert harmonic_bound < 8
    assert Fraction(64, P) < Fraction(1, 4)
    print("Primitive branching probability bound: 64/257 < 1/4")
    for depth in (1, 2):
        for parity in (0, 1):
            replay(parity, depth)
