#!/usr/bin/env python3
"""Verify the first size-nine carry using two disjoint families of subsets."""

from pathlib import Path

from verify_erdos404_prime41_size8 import ANCHOR_OFFSETS, CERTIFICATE, PRIME as P


BOUNDARY = P**9
WIDTH = 6 * P
OLD_OFFSET = 3 * P
LOW_MODULUS = P**11
ORDER = P**3
MODULUS = LOW_MODULUS * ORDER
COMPLEMENT = Path(__file__).with_name("erdos404_prime41_size9_complement.txt")


def rotation(bits: int, shift: int, order: int) -> int:
    full = (1 << order) - 1
    return ((bits << shift) | (bits >> (order - shift))) & full


def build_weights() -> list[int]:
    weights = [1]
    for offset in range(1, WIDTH):
        weights.append(weights[-1] * (BOUNDARY - WIDTH + offset) % MODULUS)
    return weights


def verify_anchors(weights: list[int]) -> None:
    for layer in range(5):
        scale = P**layer
        support = 1
        for offset in ANCHOR_OFFSETS:
            value = weights[P * layer + offset]
            digit, remainder = divmod(value, scale)
            if remainder:
                raise ValueError(f"incorrect valuation in layer {layer}")
            support |= rotation(support, digit % P, P)
        if support != (1 << P) - 1:
            raise ValueError(f"anchor coverage is incomplete in layer {layer}")


def shifts(weights: list[int], path: Path, layers: int) -> set[int]:
    if len(weights) != layers * P:
        raise ValueError("weight count does not match the reservoir width")
    forbidden = sum(1 << (layer * P + offset) for layer in range(layers) for offset in ANCHOR_OFFSETS)
    allowed = 1 << (layers * P)
    out = set()
    for line, text in enumerate(path.read_text(encoding="ascii").splitlines(), 1):
        mask = int(text, 16)
        if not 0 <= mask < allowed or mask & forbidden:
            raise ValueError(f"{path.name}:{line} uses a forbidden index")
        value = sum(weight for offset, weight in enumerate(weights) if (mask >> offset) & 1)
        digit, remainder = divmod(value % MODULUS, LOW_MODULUS)
        if remainder:
            raise ValueError(f"{path.name}:{line} changes a settled digit")
        out.add(digit)
    return out


def verify_certificate(old: Path, new: Path) -> tuple[int, int]:
    weights = build_weights()
    verify_anchors(weights)
    old_shifts = shifts(weights[OLD_OFFSET : OLD_OFFSET + 2 * P], old, 2)
    new_shifts = shifts(weights[:OLD_OFFSET], new, 3)
    old_support = sum(1 << digit for digit in old_shifts)
    combined = 0
    for shift in new_shifts:
        combined |= rotation(old_support, shift, ORDER)
    if combined != (1 << ORDER) - 1:
        raise ValueError(f"combined coverage misses {ORDER - combined.bit_count()} residues")
    return len(old_shifts), len(new_shifts)


if __name__ == "__main__":
    old, new = verify_certificate(CERTIFICATE, COMPLEMENT)
    print(f"Verified {old} + {new} shifts covering all {ORDER} upper residues at 41^9.")
