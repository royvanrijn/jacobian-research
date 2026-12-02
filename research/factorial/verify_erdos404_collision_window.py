#!/usr/bin/env python3
"""Build the prime-41 constant–derivative windows and check their local alphabets."""

import argparse
from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction

from verify_erdos404_prime41_size8 import ANCHOR_OFFSETS, PRIME


SUFFIX_DIGITS = 6
LEFT_OFFSETS = (1, 8, 9, 11, 12, 15, 16, 17, 21, 23, 27, 31, 33, 34, 35, 36, 37)
RIGHT_OFFSETS = (6, 7, 13, 14, 18, 19, 20, 22, 24, 25, 26, 28, 29, 30, 32, 38, 39, 40)


@dataclass(frozen=True)
class Window:
    jump: int
    width: int
    depth: int
    protected_layers: tuple[int, ...]
    families: tuple[tuple[int, ...], tuple[int, ...]]

    @property
    def full_constant_precision(self) -> int:
        return self.depth + self.jump

    @property
    def low_constant_precision(self) -> int:
        return self.depth + SUFFIX_DIGITS


def factorial_valuation(n: int) -> int:
    if n < 0:
        raise ValueError("factorial index must be nonnegative")
    result = 0
    while n:
        n //= PRIME
        result += n
    return result


def fits_smaller_windows(layers: int) -> bool:
    period = PRIME
    jump = 2
    while period < layers:
        previous = ((layers - 1) // period) * period
        if layers - previous < jump:
            return False
        period *= PRIME
        jump += 1
    return True


def build_window(jump: int, *, wide: bool = False) -> Window:
    """Use a safe cut and keep each assumed smaller-jump window reserved."""
    if jump < 8:
        raise ValueError("a window needs a jump size of at least eight")
    depth_limit = jump if wide else jump - SUFFIX_DIGITS
    cap = (PRIME - 1) * depth_limit // PRIME
    layers = cap
    while not fits_smaller_windows(layers):
        layers -= 1
    width = PRIME * layers
    depth = factorial_valuation(width - 1)

    protected = {layers - 1}
    period = PRIME
    size = 2
    while period < layers:
        for distance in range(period, layers, period):
            if distance % (period * PRIME) == 0:
                continue
            end = layers - distance
            protected.update(range(end - size, end))
        period *= PRIME
        size += 1

    first, second = [], []
    free_layers = [layer for layer in range(layers) if layer not in protected]
    for number, layer in enumerate(free_layers):
        left, right = (RIGHT_OFFSETS, LEFT_OFFSETS) if number % 2 else (LEFT_OFFSETS, RIGHT_OFFSETS)
        first.extend(layer * PRIME + offset for offset in left)
        second.extend(layer * PRIME + offset for offset in right)
    if depth > depth_limit or min(protected) < 0 or abs(len(first) - len(second)) > 1:
        raise ValueError("invalid aligned window")
    if 1600 * PRIME * (len(first) + len(second)) < 35 * (1519 * width - 1600 * PRIME):
        raise ValueError("free-site lower bound violated")
    return Window(jump, width, depth, tuple(sorted(protected)), (tuple(first), tuple(second)))


def factorial_jets(width: int, constant_precision: int, derivative_precision: int) -> Iterator[tuple[int, int]]:
    """Stream constant and derivative residues, preserving the valuation offsets."""
    if width < 1 or min(constant_precision, derivative_precision) < 0:
        raise ValueError("width must be positive and precisions nonnegative")
    constant_modulus = PRIME**constant_precision
    derivative_modulus = PRIME**derivative_precision
    recurrence_modulus = max(constant_modulus, derivative_modulus)
    constant, derivative = 1 % recurrence_modulus, 0
    yield constant % constant_modulus, derivative
    for factor in range(1 - width, 0):
        derivative = (constant + factor * derivative) % derivative_modulus
        constant = factor * constant % recurrence_modulus
        yield constant % constant_modulus, derivative


def subset_counts(weights: list[int], modulus: int) -> list[int]:
    counts = [0] * modulus
    counts[0] = 1
    for weight in weights:
        counts = [count + counts[(residue - weight) % modulus] for residue, count in enumerate(counts)]
    return counts


def verify_local_alphabets() -> list[tuple[int, int, int]]:
    offsets = (*ANCHOR_OFFSETS, *LEFT_OFFSETS, *RIGHT_OFFSETS)
    if sorted(offsets) != list(range(PRIME)):
        raise ValueError("the fixed layer sets do not partition the offsets")
    weights = [constant for constant, _ in factorial_jets(PRIME, 2, 0)]
    anchor_counts = subset_counts([weights[i] for i in ANCHOR_OFFSETS], PRIME)
    if not all(anchor_counts):
        raise ValueError("the reserved offsets miss an ordinary digit")
    statistics = []
    for offsets in (LEFT_OFFSETS, RIGHT_OFFSETS):
        counts = subset_counts([weights[i] for i in offsets], PRIME**2)
        if not all(counts):
            raise ValueError("a free family misses an ordinary dual-number residue")
        statistics.append((min(counts), max(counts), sum(count * count for count in counts)))
    return statistics


def distinct_subsums(weights: list[tuple[int, int]], moduli: tuple[int, int]) -> bool:
    sums = {(0, 0)}
    constant_modulus, derivative_modulus = moduli
    for constant, derivative in weights:
        shifted = {
            ((x + constant) % constant_modulus, (y + derivative) % derivative_modulus)
            for x, y in sums
        }
        if not sums.isdisjoint(shifted):
            return False
        sums.update(shifted)
    return True


def diagonal_bound(window: Window, energies: dict[int, int]) -> tuple[Fraction, Fraction]:
    """Lower bounds on the full scaled ratios via ordinary-layer and tail collisions."""
    last_layer = window.width // PRIME - 2
    if window.width >= PRIME**2 or last_layer < 0 or window.protected_layers != (last_layer + 1,):
        raise ValueError("this calibration requires ordinary internal layers and a reserved terminal layer")
    constant_precision, derivative_precision = window.low_constant_precision, window.depth
    if constant_precision <= last_layer or derivative_precision < last_layer:
        raise ValueError("the lower congruence kernel must lie in the final free layer's lattice")
    moduli = (PRIME**constant_precision, PRIME**derivative_precision)
    weights = list(factorial_jets(window.width, constant_precision, derivative_precision))
    scaled_bounds = []
    for family in window.families:
        counts = [0] * (last_layer + 1)
        for offset in family:
            counts[offset // PRIME] += 1
        tail = [weights[offset] for offset in family if offset // PRIME == last_layer]
        if not distinct_subsums(tail, moduli):
            raise ValueError("last free layer has a collision at lower precision")
        bound = Fraction(PRIME**(window.jump - SUFFIX_DIGITS))
        for count in counts[:-1]:
            bound *= Fraction(2**count, energies[count])
        scaled_bounds.append(bound)
    first, second = scaled_bounds
    return first, second


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jump", type=int, nargs="+", help="jump sizes to build")
    parser.add_argument("--calibrate", action="store_true", help="bound the full collision ratios in short ordinary windows")
    parser.add_argument("--wide", action="store_true", help="use D <= r and absorb the common lower translation with the anchors")
    args = parser.parse_args()
    statistics = verify_local_alphabets()
    if 2**53165 <= PRIME**9840:
        raise ValueError("the claimed asymptotic entropy surplus is nonpositive")
    print(f"Ordinary joint-layer minimum, maximum, squared mass counts: {statistics}")
    energies = {len(offsets): row[2] for offsets, row in zip((LEFT_OFFSETS, RIGHT_OFFSETS), statistics)}
    for jump in args.jump:
        window = build_window(jump, wide=args.wide)
        bits = (PRIME**(2 * window.depth + jump) - 1).bit_length()
        first, second = map(len, window.families)
        print(f"r={jump} W={window.width} D={window.depth} free=({first},{second}) joint_bits={bits}")
        if args.calibrate:
            bounds = diagonal_bound(window, energies)
            for family, bound in enumerate(bounds, 1):
                outcome = "criterion fails" if bound >= 2 else "inconclusive"
                print(f"  Family {family}: scaled ratio >= {bound} ({outcome})")


if __name__ == "__main__":
    main()
