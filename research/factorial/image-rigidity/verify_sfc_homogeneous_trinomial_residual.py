#!/usr/bin/env python3
"""Exhaust the ordinary trinomial residual below a supplied interior cutoff."""

import argparse
from itertools import chain
from math import comb, isqrt

from sympy import nextprime

from verify_sfc_axis_integral_resultant_sieve import (
    decoupled_integer_roots,
    modular_factorials,
    ordinary_nonzero,
)

VERIFIED_OFFSET = 12
VERIFIED_SPAN = 80
ANGULAR_DIAMETER = 44


def angular_gap_cap(degree):
    """Integer gap above which the separated-singleton test applies."""
    bits = (2304 * (degree + 1) * (degree + 2)**4).bit_length()
    return isqrt((7 * (degree + 2) * bits - 1) // 5)


def angular_span_cap(degree):
    return isqrt((ANGULAR_DIAMETER // 2)**2 * (degree + 2) - 1)


def mixed_degree_stop(offset):
    """Exclusive degree bound for any mixed-axis survivor at this offset."""
    outer_stop = max(4 * offset, 1024)
    gap = angular_gap_cap(outer_stop)
    square = (ANGULAR_DIAMETER // 2)**2
    half = square // 2
    # Complete the square in (degree-2*offset)^2 < square*(degree+2).
    span_stop = 2 * offset + half + isqrt(half**2 + 2 * square * (offset + 1) - 1) + 1
    return min(outer_stop, 2 * offset + gap + 1, span_stop)


def mixed_axis_first_ranges(offset):
    """For each viable degree, second, right give the range of first offsets."""
    for degree in range(2 * offset, mixed_degree_stop(offset)):
        span = angular_span_cap(degree)
        gap = min(angular_gap_cap(degree), span)
        threshold = max(0, degree - offset - gap)
        # One of the offsets second,right equals offset. Assign the tie to second.
        pairs = chain(
            ((offset, right) for right in range(threshold, offset + 1)),
            ((second, offset) for second in range(max(1, threshold), offset)),
        )
        for second, right in pairs:
            last = degree - right
            if second >= last:
                continue
            first_start = max(0, second - gap, last - span)
            first_stop = min(second, last - VERIFIED_SPAN)
            yield degree, second, right, range(first_start, first_stop)


def mixed_axis_candidates(offset):
    for degree, second, right, first_range in mixed_axis_first_ranges(offset):
        for first in first_range:
            yield degree, (first, second, right)


def same_axis_candidates(maximum):
    for last in range(VERIFIED_OFFSET + 1, maximum + 1):
        span = isqrt(ANGULAR_DIAMETER**2 * (last + 1) - 1)
        for first in range(max(0, last - span), last - VERIFIED_SPAN):
            for second in range(first + 1, last):
                yield first, second, last


def plan(maximum):
    """Bound check counts with integer arithmetic, even at very large cutoffs."""
    same_profiles = comb(maximum + 1, 3) - comb(VERIFIED_OFFSET + 1, 3)
    # Subtract exact counts of pairs with total span <= VERIFIED_SPAN.
    for span in range(2, min(VERIFIED_SPAN, maximum) + 1):
        first_last = max(VERIFIED_OFFSET + 1, span)
        same_profiles -= (maximum + 1 - first_last) * (span - 1)
    if maximum <= VERIFIED_OFFSET:
        return 0, 0, 0, 0
    span = min(maximum, isqrt(ANGULAR_DIAMETER**2 * (maximum + 1) - 1))
    per_offset = max(0, comb(span, 2) - comb(VERIFIED_SPAN, 2))
    same_profiles = min(same_profiles, (maximum - VERIFIED_OFFSET) * per_offset)
    degree_stop = mixed_degree_stop(maximum)
    gap = min(angular_gap_cap(degree_stop), angular_span_cap(degree_stop))
    mixed_tests = (maximum - VERIFIED_OFFSET) * gap * (gap + 1)**2
    return same_profiles, 18 * span * same_profiles, mixed_tests, degree_stop


def verify(maximum):
    same_count = 0
    for offsets in same_axis_candidates(maximum):
        maximum_here = offsets[-1]
        roots = decoupled_integer_roots(offsets, False)
        bad = sorted(degree for degree in roots if degree >= 2 * maximum_here)
        if bad:
            raise ArithmeticError(f"Exact same-axis common zero: {offsets=}, degrees={bad}")
        same_count += 1

    mixed_count = 0
    if maximum > VERIFIED_OFFSET:
        limit = 3 * mixed_degree_stop(maximum)
        prime = int(nextprime(limit))
        residues = modular_factorials(prime, limit)
        for offset in range(VERIFIED_OFFSET + 1, maximum + 1):
            for degree, offsets in mixed_axis_candidates(offset):
                if not ordinary_nonzero(degree, offsets, True, prime, residues):
                    raise ArithmeticError(f"Exact mixed-axis common zero at {degree=}, {offsets=}")
                mixed_count += 1
    print(f"Verified {same_count} same-axis profiles and {mixed_count} mixed-axis degrees.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-axis-offset", type=int, required=True)
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--count-mixed", action="store_true")
    args = parser.parse_args()
    maximum = args.max_axis_offset
    if maximum < 0:
        parser.error("the axis-offset bound must be nonnegative")
    same, integer_roots, mixed, degree_stop = plan(maximum)
    print(f"Maximum smaller exponent: {maximum}")
    print(f"Same-axis integral root computations, upper bound: {same}")
    print(f"Same-axis candidate integer roots, upper bound: {integer_roots}")
    print(f"Mixed-axis ordinary tests, upper bound: {mixed}")
    print(f"Mixed-axis degree bound (exclusive): {degree_stop}")
    if args.count_mixed:
        exact = sum(
            len(first_range) for offset in range(VERIFIED_OFFSET + 1, maximum + 1)
            for _, _, _, first_range in mixed_axis_first_ranges(offset)
        )
        print(f"Mixed-axis ordinary tests, exact candidate count: {exact}")
    if not args.plan_only:
        verify(maximum)


if __name__ == "__main__":
    main()
