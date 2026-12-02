#!/usr/bin/env python3
"""Replay the remaining ordinary profiles in a bounded translation box."""

import argparse
from functools import cache
from math import isqrt


SCALE = 1 << 96
ERROR_NUMERATOR = 2304 * SCALE**2


def degree_cutoff(bound):
    root_bound = isqrt(bound) + 1
    max_entry = bound + 37 + 12 * root_bound
    inverse_delta = 2 * (max_entry + 1) * (max_entry + 2)
    inverse_moment = 32 * (max_entry + 1)**2
    kernel_precision = (4608 * inverse_delta**2 * inverse_moment**4).bit_length()
    return max(4 * max_entry + 2, 8 * kernel_precision - 2)


def near_gap_cap(height):
    # A gap at least 36+12 sqrt(height+1) is angularly separated.
    threshold = 144 * (height + 1)
    return 35 + isqrt(threshold - 1) + 1


def binomial_row(degree):
    entries = [1]
    for index in range(1, degree + 1):
        entries.append(entries[-1] * (degree - index + 1) // index)
    return entries


def certify_degree(degree, bound):
    first, second, third = (binomial_row(order * degree) for order in (1, 2, 3))

    @cache
    def quadratic(i, j):
        return SCALE * first[i] * first[j] // second[i + j]

    @cache
    def cubic(i, j, k):
        return SCALE * first[i] * first[j] * first[k] // third[i + j + k]

    checked = 0
    for left in range(bound + 1):
        for right in range(bound + 1):
            low, high = left, degree - right
            if high - low <= 80:
                continue
            left_cap = min(high - 1, low + near_gap_cap(left))
            right_start = max(left_cap + 1, high - near_gap_cap(right))
            candidates = (*range(low + 1, left_cap + 1), *range(right_start, high))
            pure_low = quadratic(low, low)
            pure_high = quadratic(high, high)
            pair_low_high = quadratic(low, high)
            a_quad = pure_low + pure_high - 2 * pair_low_high
            d_cubic = (
                cubic(low, low, low) - 3 * cubic(low, low, high)
                + 3 * cubic(low, high, high) - cubic(high, high, high)
            )
            for middle in candidates:
                pair_middle_high = quadratic(middle, high)
                b_quad = 2 * (
                    quadratic(low, middle) - pair_low_high - pair_middle_high + pure_high
                )
                c_quad = quadratic(middle, middle) - 2 * pair_middle_high + pure_high
                f_cubic = 3 * (
                    cubic(low, middle, middle) - 2 * cubic(low, middle, high)
                    + cubic(low, high, high) - cubic(middle, middle, high)
                    + 2 * cubic(middle, high, high) - cubic(high, high, high)
                )
                g_cubic = (
                    cubic(middle, middle, middle) - 3 * cubic(middle, middle, high)
                    + 3 * cubic(middle, high, high) - cubic(high, high, high)
                )
                remainder = (
                    c_quad**2 * d_cubic + a_quad * b_quad * g_cubic
                    - a_quad * c_quad * f_cubic
                )
                if remainder <= ERROR_NUMERATOR:
                    raise ArithmeticError(
                        f"Strict sign was not certified at {degree=}, {low=}, {middle=}, {high=}."
                    )
                checked += 1
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound", type=int, default=8, help="cap on both ordinary translations")
    args = parser.parse_args()
    if args.bound < 0:
        parser.error("--bound must be nonnegative")
    cutoff = degree_cutoff(args.bound)
    count = sum(certify_degree(degree, args.bound) for degree in range(81, cutoff))
    print(f"Translation cap {args.bound}, degree cutoff {cutoff}: {count} exact checks passed.")


if __name__ == "__main__":
    main()
