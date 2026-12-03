#!/usr/bin/env python3
"""Replay two successive greedy anchor mergers at an actual 257-adic boundary."""

P = 257


def digit_support(weights, modulus=P):
    """Subset sums stored as a cyclic bitmap."""
    support = 1
    mask = (1 << modulus) - 1
    for weight in weights:
        digit = weight % modulus
        rotated = (support << digit) | (support >> (modulus - digit))
        support |= rotated & mask
    return support


def main():
    boundary = P**2
    width = 2 * P
    modulus = P**3
    weights = [1]
    for offset in range(1, width):
        weights.append(weights[-1] * (boundary - width + offset) % modulus)

    first_pool = range(37)
    second_pool = range(385, 422)
    first_mask = (2, 3, 4, 5, 6, 11, 12, 14, 15, 16, 17, 18, 21, 23)
    second_mask = (385, 386, 387, 389, 390, 391, 392, 393, 394, 395, 397, 401)
    assert set(first_mask) <= set(first_pool) and len(set(first_mask)) == len(first_mask)
    assert set(second_mask) <= set(second_pool) and len(set(second_mask)) == len(second_mask)
    assert 37 not in first_pool and P not in second_pool
    assert weights[37] % P != 0
    assert weights[P] % P == 0 and weights[P] % P**2 != 0
    assert all(weights[offset] % P == 0 for offset in second_pool)
    assert digit_support(weights[offset] for offset in first_pool).bit_count() == P
    assert digit_support(weights[offset] // P for offset in second_pool).bit_count() == P

    first = (weights[37] + sum(weights[offset] for offset in first_mask)) % modulus
    second = (weights[P] + sum(weights[offset] for offset in second_mask)) % modulus
    assert first == second == 128 * P**2
    first_carries = (0, first // P)
    second_shifts = (0, second // P)
    assert all(carry % P == 0 for carry in first_carries + second_shifts)
    final = sorted(
        ((carry + shift) // P) % P
        for carry in first_carries
        for shift in second_shifts
    )
    assert final == [0, 128, 128, 256]
    print("Both anchor pools cover their digit. Final high carries:", final)


def translated_layer_covers():
    modulus = P**2
    ordinary = {4, 9, 43, 115, 143, 165, 199, 211, 234}
    available = [offset for offset in range(P) if offset not in ordinary]
    templates = [available[index::11][:21] for index in range(11)]
    assert {len(template) for template in templates} == {21}
    assert len({offset for template in templates for offset in template}) == 11 * 21
    for parameter in range(P):
        weights = [1]
        for offset in range(1, P):
            weights.append(weights[-1] * (P * parameter + offset) % modulus)
        for template in templates:
            support = digit_support((weights[offset] for offset in template), modulus)
            assert support.bit_count() == modulus, (parameter, template)
    print("All 2,827 translated-layer tests cover modulo 257^2.")


if __name__ == "__main__":
    main()
    translated_layer_covers()
