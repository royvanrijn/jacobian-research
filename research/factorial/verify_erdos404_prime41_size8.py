#!/usr/bin/env python3
"""Check the eight-digit local cover at boundaries divisible by 41^8."""

from pathlib import Path


PRIME = 41
ANCHOR_OFFSETS = (0, 2, 3, 4, 5, 10)
PREFIX_WIDTH = 2 * PRIME
WIDTH = 3 * PRIME
LOW_MODULUS = PRIME**8
UPPER_MODULUS = PRIME**2
CERTIFICATE = Path(__file__).with_name("erdos404_prime41_size8_witnesses.txt")


def rotate(support: int, shift: int, modulus: int, full: int) -> int:
    return ((support << shift) | (support >> (modulus - shift))) & full


def affine_weights() -> list[tuple[int, int]]:
    """Return the constant mod 41^10 and linear coefficient mod 41^2."""
    constant, derivative = 1, 0
    weights = [(constant, derivative)]
    for offset in range(1, PREFIX_WIDTH):
        factor = offset - WIDTH
        derivative = (derivative * factor + constant) % UPPER_MODULUS
        constant = (constant * factor) % (LOW_MODULUS * UPPER_MODULUS)
        weights.append((constant, derivative))
    return weights


def verify_anchor(weights: list[tuple[int, int]]) -> int:
    """Check the disjoint correcting terms for the two low digits."""
    anchor_mask = 0
    full = (1 << PRIME) - 1
    for layer in range(2):
        divisor = PRIME**layer
        support = 1
        for offset in ANCHOR_OFFSETS:
            index = layer * PRIME + offset
            anchor_mask |= 1 << index
            weight = weights[index][0]
            if weight % divisor:
                raise ValueError(f"anchor valuation at offset {index}")
            digit = (weight // divisor) % PRIME
            support |= rotate(support, digit, PRIME, full)
        if support != full:
            raise ValueError(f"incomplete anchor in layer {layer}")
    return anchor_mask


def verify_certificate(path: Path) -> int:
    weights = affine_weights()
    anchor_mask = verify_anchor(weights)
    intercepts = [0] * UPPER_MODULUS
    previous = -1
    count = 0
    with path.open(encoding="ascii") as certificate:
        for count, line in enumerate(certificate, 1):
            mask = int(line, 16)
            if not previous < mask < 1 << PREFIX_WIDTH or mask & anchor_mask:
                raise ValueError(f"invalid or unsorted reservoir mask on line {count}")
            previous = mask
            constant, derivative = 0, 0
            while mask:
                bit = mask & -mask
                weight, slope = weights[bit.bit_length() - 1]
                constant += weight
                derivative += slope
                mask ^= bit
            intercept, remainder = divmod(constant, LOW_MODULUS)
            if remainder:
                raise ValueError(f"reservoir mask on line {count} changes settled digits")
            intercepts[derivative % UPPER_MODULUS] |= 1 << (intercept % UPPER_MODULUS)

    slopes = [(slope, support) for slope, support in enumerate(intercepts) if support]
    full = (1 << UPPER_MODULUS) - 1
    for boundary_class in range(UPPER_MODULUS):
        support = 0
        for slope, choices in slopes:
            shift = (boundary_class * slope) % UPPER_MODULUS
            support |= rotate(choices, shift, UPPER_MODULUS, full)
            if support == full:
                break
        if support != full:
            raise ValueError(f"incomplete upper coverage at N/41^8 = {boundary_class} mod 41^2")
    return count


if __name__ == "__main__":
    witnesses = verify_certificate(CERTIFICATE)
    print(f"Verified {witnesses} masks and all {UPPER_MODULUS} classes of N/41^8 modulo 41^2.")
