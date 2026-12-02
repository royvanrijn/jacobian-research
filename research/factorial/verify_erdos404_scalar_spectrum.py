#!/usr/bin/env python3
"""Check complementary scalar Fourier masses on small projections of wide windows."""

import argparse
from fractions import Fraction
from math import isqrt

from verify_erdos404_collision_window import (
    LEFT_OFFSETS,
    PRIME,
    RIGHT_OFFSETS,
    build_window,
    distinct_subsums,
    factorial_jets,
    subset_counts,
)


def projected_counts(weights: list[int], modulus: int) -> list[int]:
    nonzero = [weight % modulus for weight in weights if weight % modulus]
    return subset_counts(nonzero, modulus)


def same_low_correlations(counts: list[int], low: int) -> list[int]:
    """Count differences that preserve the low residue via exact packed convolution."""
    upper = len(counts) // low
    slot = (2 * sum(counts).bit_length() + 7) // 8
    correlations = [0] * upper
    for residue in range(low):
        row = counts[residue::low]
        if not any(row):
            continue
        packed = [count.to_bytes(slot, "little") for count in row]
        forward = int.from_bytes(b"".join(packed), "little")
        reverse = int.from_bytes(b"".join(reversed(packed)), "little")
        product = (forward * reverse).to_bytes((2 * upper - 1) * slot, "little")
        for index in range(2 * upper - 1):
            count = int.from_bytes(product[index * slot : (index + 1) * slot], "little")
            correlations[(index - upper + 1) % upper] += count
    return correlations


def spectral_masses(left: list[int], right: list[int], low: int, upper: int) -> tuple[Fraction, Fraction, Fraction]:
    modulus = low * upper
    first = projected_counts(left, modulus)
    second = projected_counts(right, modulus)
    if low == 1:
        left_mass = Fraction(upper * sum(value * value for value in first), sum(first)**2)
        right_mass = Fraction(upper * sum(value * value for value in second), sum(second)**2)
        union = projected_counts(left + right, modulus)
        cross = Fraction(upper * sum(value * value for value in union), sum(union)**2)
    else:
        left_corr = same_low_correlations(first, low)
        right_corr = same_low_correlations(second, low)
        left_denominator, right_denominator = sum(left_corr), sum(right_corr)
        left_mass = Fraction(upper * left_corr[0], left_denominator)
        right_mass = Fraction(upper * right_corr[0], right_denominator)
        cross = Fraction(upper * sum(a * b for a, b in zip(left_corr, right_corr)),
                         left_denominator * right_denominator)
    return left_mass, right_mass, cross


def ceil_scaled_root(value: Fraction, scale: int) -> int:
    square = value * scale**2
    ceiling = -(-square.numerator // square.denominator)
    root = isqrt(ceiling)
    return root + (root * root < ceiling)


def overlap_bound(left: list[int], right: list[int], low: int, upper_digits: int) -> tuple[Fraction, Fraction]:
    scale = 10**24
    previous_cross = Fraction(1)
    scaled_bound = 0
    for level in range(1, upper_digits + 1):
        left_mass, right_mass, cross = spectral_masses(left, right, low, PRIME**level)
        shell_size = (PRIME - 1) * PRIME**(level - 1)
        difference = cross - previous_cross
        if difference < 0:
            raise ValueError("negative squared Fourier mass on a conductor shell")
        scaled_bound += ceil_scaled_root(shell_size * difference, scale)
        previous_cross = cross
    return Fraction(scaled_bound, scale), (left_mass - 1) * (right_mass - 1)


def projected_families(jump: int, thin: bool) -> tuple[list[int], list[int], int, int, int]:
    window = build_window(jump, wide=True)
    terminal_start = window.width - 2 * PRIME
    offsets = {tuple(i - terminal_start for i in family if i >= terminal_start)
               for family in window.families}
    if offsets != {LEFT_OFFSETS, RIGHT_OFFSETS}:
        raise ValueError("unexpected split in the last free layer")
    precision = 4 if thin else 3
    # At every size-jump boundary, N vanishes at this projected precision.
    weights = [constant for constant, _ in factorial_jets(window.width, precision, 0)]
    first, second = window.families
    if not thin:
        return [weights[i] for i in first], [weights[i] for i in second], PRIME, 2, window.width

    if any(not any(weights[i] % PRIME for i in family if i < PRIME) for family in (first, second)):
        raise ValueError("each thinned family needs a distinct free lower unit")
    left = [weights[i] for i in first if PRIME <= i < 2 * PRIME][:14]
    right = [weights[i] for i in second if 2 * PRIME <= i < 4 * PRIME]
    if len(left) != 14 or not right or any(value % PRIME for value in left):
        raise ValueError("the thinned families have an invalid valuation layout")
    if any(value % PRIME**2 for value in right):
        raise ValueError("the right thinned family must lie in the second scalar ideal")
    # Each optional unit only translates its upper fibre. Both lower labels
    # give the same energies, computed from the tails divided by p.
    return [value // PRIME for value in left], [value // PRIME for value in right], 1, 3, window.width


def verify_terminal_injectivity() -> None:
    weights = list(factorial_jets(2 * PRIME, 7, 0))
    for offsets in (LEFT_OFFSETS, RIGHT_OFFSETS):
        if not distinct_subsums([weights[i] for i in offsets], (PRIME**7, 1)):
            raise ValueError("a terminal family has a collision modulo 41^7")


def terminal_overlap_bound() -> Fraction:
    # This layer starts at valuation D-1. The factor at its start
    # acts by a common unit after dropping the first D-1 digits.
    weights = [constant for constant, _ in factorial_jets(2 * PRIME, 3, 0)]
    left = [weights[i] for i in LEFT_OFFSETS]
    right = [weights[i] for i in RIGHT_OFFSETS]
    bound, _ = overlap_bound(left, right, PRIME, 2)
    return bound


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jump", type=int, nargs="+", help="jump sizes to build")
    parser.add_argument("--thin", action="store_true", help="use sparse, genuinely conditioned families modulo 41^4")
    args = parser.parse_args()
    verify_terminal_injectivity()
    print("Terminal families have 131072 and 262144 distinct lower sums modulo 41^7.")
    terminal_bound = terminal_overlap_bound()
    if terminal_bound >= Fraction(352, 1000):
        raise ValueError("terminal two-shell bound failed")
    print(f"Terminal two-shell overlap <= {float(terminal_bound):.12g} at s=0.")
    for jump in args.jump:
        left, right, low, upper_digits, width = projected_families(jump, args.thin)
        bound, separate_squared = overlap_bound(left, right, low, upper_digits)
        expected = Fraction(34, 1000) if args.thin else Fraction(4, 10**11)
        if 10 <= jump <= 19 and (bound >= expected or (args.thin and separate_squared <= 12**2)):
            raise ValueError(f"projected calibration bound failed at jump size {jump}")
        print(f"r={jump} W={width} overlap <= {float(bound):.12g}; "
              f"separate bound squared = {float(separate_squared):.12g}")


if __name__ == "__main__":
    main()
