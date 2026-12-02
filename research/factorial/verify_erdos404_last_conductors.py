#!/usr/bin/env python3
"""Check mixed precisions and final-digit parameter dependence exactly."""

from collections import Counter

from verify_erdos404_dense_window import fine_width
from verify_erdos404_prime41_size12_affine_catalogue import P, free_sites


def valuation(n: int) -> int:
    assert n != 0
    result = 0
    while n % P == 0:
        result += 1
        n //= P
    return result


def final_digits(width: int) -> int:
    gap = 0
    while P**gap < 16 * width:
        gap += 1
    return gap


def factorial_products(boundary: int, width: int, modulus: int) -> list[int]:
    weights = [1]
    for j in range(1, width):
        weights.append(weights[-1] * (boundary - width + j) % modulus)
    return weights


def primary_sites(width: int) -> list[int]:
    assert width % P == 0 and width < P**3
    interior = {
        site
        for boundary in range(width - P**2, 0, -P**2)
        for site in range(boundary - P, boundary)
    }
    return [site for site in free_sites(width) if site not in interior]


def check_affine(r: int, width: int, valuation_span: int, actual: list[int],
                 cutoffs: list[int], surrogate: list[int]) -> None:
    boundary = P**r
    modulus = P**(valuation_span + r)
    derivative_modulus = P**valuation_span
    constant, derivative = 1, 0
    previous_constant, previous_derivative = 1, 0
    for j in range(width):
        factor = j - width
        if j:
            constant, derivative = (
                factor * constant % modulus,
                (constant + factor * derivative) % derivative_modulus,
            )
        assert actual[j] == (constant + boundary * derivative) % modulus
        derivative_cutoff = P**(cutoffs[j] - r)
        new_derivative = derivative % derivative_cutoff
        new_constant = surrogate[j] - boundary * new_derivative
        constant_cutoff = boundary * derivative_cutoff
        assert (new_constant - constant) % constant_cutoff == 0
        if j:
            assert (new_constant - factor * previous_constant) % constant_cutoff == 0
            assert (new_derivative - previous_constant
                    - factor * previous_derivative) % derivative_cutoff == 0
        previous_constant, previous_derivative = new_constant, new_derivative


def check_parameter_cutoff(r: int, width: int, span: int, gap: int,
                           actual: list[int]) -> None:
    assert width % P == 0 and gap <= span and 2 * gap <= span + r
    boundary = P**r
    modulus, high_order = P**(span + r), P**gap
    coarse = modulus // high_order
    parameter = high_order - 1
    other = factorial_products(boundary + coarse * parameter, width, modulus)
    cutoff = P * (gap + 1)
    derivative = 0
    last_sensitive = 0
    for j in range(1, width):
        factor = boundary - width + j
        derivative = (actual[j - 1] + factor * derivative) % high_order
        assert (other[j] - actual[j]) % modulus == coarse * (parameter * derivative % high_order)
        if derivative:
            last_sensitive = j
    assert last_sensitive < cutoff
    print(f"Depth {r}, W={width}: last parameter-sensitive offset {last_sensitive}, "
          f"stationary from offset {cutoff} in the test at u=1 modulo 41^{span-gap}.")


def replay(r: int, width: int) -> None:
    boundary = P**r
    assert 1 < width < boundary
    valuations = [0]
    for j in range(1, width):
        valuations.append(valuations[-1] + valuation(width - j))
    D = valuations[-1]
    full = D + r
    modulus = P**full
    gap = final_digits(width)
    common = full - gap
    assert common >= max(D + 8, r) and D <= r

    actual = factorial_products(boundary, width, modulus)
    cutoffs = [max(common, e + r - 1) for e in valuations]
    surrogate = []
    for weight, e, c in zip(actual, valuations, cutoffs, strict=True):
        scale = P**c
        residue = weight % scale
        signed = residue - scale if residue > scale // 2 else residue
        assert valuation(weight) == valuation(signed) == e
        surrogate.append(signed)
    for j in range(1, width):
        edge_error = surrogate[j] - (boundary - width + j) * surrogate[j - 1]
        assert edge_error % P**cutoffs[j] == 0
    check_affine(r, width, D, actual, cutoffs, surrogate)

    sites = primary_sites(width)
    assert max(Counter(valuations[j] for j in sites).values()) <= 35
    low = sum(min(0, surrogate[j]) for j in sites)
    high = sum(max(0, surrogate[j]) for j in sites)
    height = high - low
    assert 32 * height < 15 * modulus
    lower_modulus, upper_order = P**(D + 8), P**(r - 8)
    assert 2 * (1 + height // lower_modulus) < upper_order
    differences = [actual[j] - surrogate[j] for j in sites
                   if (actual[j] - surrogate[j]) % modulus]
    first_change = min(valuation(difference) + 1 for difference in differences)
    assert first_change > common
    per_mille = (1000 * height + modulus - 1) // modulus
    print(f"Depth {r}, W={width}: match through 41^{common} of 41^{full}; "
          f"first changed primary digit {first_change}, interval < {per_mille}/1000 of Q.")

    if r == 12:
        check_depth_twelve_witness(sites, actual, modulus, lower_modulus, low, high)
    check_parameter_cutoff(r, width, D, gap, actual)


def check_depth_twelve_witness(sites: list[int], weights: list[int], modulus: int,
                              lower_modulus: int, low: int, high: int) -> None:
    # One packed catalogue mask on the 293 primary sites of the W451 window.
    raw = bytes.fromhex("00000000000000000000000000000000000000000080323a5b0f04c2d15a551e868672890f")
    mask = int.from_bytes(raw, "little")
    assert len(sites) == 293 and mask >> len(sites) == 0
    value = sum(weights[j] for i, j in enumerate(sites) if mask >> i & 1) % modulus
    assert value == 2_013_758 * lower_modulus
    assert all(not low <= lift <= high for lift in (value, value - modulus))
    print("The actual depth-twelve primary residue 2,013,758 × 41^18 is outside the interval modulo Q.")


if __name__ == "__main__":
    replay(12, 451)
    for depth in (20, 40, 80, 160, 320):
        replay(depth, fine_width(depth))
    depth = 640
    width = fine_width(depth)
    span = sum(valuation(j) for j in range(1, width))
    check_parameter_cutoff(depth, width, span, final_digits(width),
                           factorial_products(P**depth, width, P**(span + depth)))
