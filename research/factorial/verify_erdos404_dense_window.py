#!/usr/bin/env python3
"""Verify the finite parts of the aligned-window capacity bounds."""

from fractions import Fraction

from verify_erdos404_prime41_size12_affine_catalogue import free_sites


PRIME = 41


def largest_power(bound: int) -> int:
    power = 1
    while power * PRIME <= bound:
        power *= PRIME
    return power


def coarse_width(depth: int) -> int:
    bound = 40 * (depth - 8)
    step = largest_power(bound)
    return bound // step * step


def fine_width(depth: int, slope: int = 40) -> int:
    if depth <= 21:
        return 533
    if depth == 22:
        return 574
    bound = slope * (depth - 8)
    step = max(PRIME, largest_power(bound) // PRIME)
    return max(574, bound // step * step)


def factorial_valuation(n: int) -> int:
    result = 0
    while n:
        n //= PRIME
        result += n
    return result


def primary_sites(width: int) -> int:
    assert width % PRIME == 0 and 3 * PRIME <= width < PRIME**3
    # At these widths only size-two interior windows have to be removed.
    # Each protects one whole layer and is disjoint from the final layer.
    interior = (width - 1) // PRIME**2
    return 35 * (width // PRIME - 1 - interior) - 57


def balanced_capacity(width: int) -> int:
    return primary_sites(width) // 2


def final_digits(width: int) -> int:
    exponent, order = 0, 1
    while order < 16 * width:
        exponent += 1
        order *= PRIME
    return exponent


def contiguous_capacity(width: int, r: int, coarse_bits: int) -> bool:
    span = factorial_valuation(width-1)
    bits_at_valuation = [(PRIME**(span+r-e)).bit_length() for e in range(span+1)]
    layer_valuations = [span-factorial_valuation(width-1-j) for j in range(0, width, PRIME)]
    valuations = [layer_valuations[j//PRIME] for j in free_sites(width)
                  if (width-(j//PRIME+1)*PRIME) % PRIME**2]
    count = len(valuations)
    assert count == primary_sites(width)
    # A cut b is valid for C if its suffix meets C's effective modulus.
    # For B starting at a, any such b at or beyond its minimum length works.
    last_c_cut = max((b for b, e in enumerate(valuations)
                      if count-b >= bits_at_valuation[e]), default=-1)
    return any(a+bits_at_valuation[valuations[a]] <= last_c_cut
               for a in range(coarse_bits, count))


def check_three_reservoir_capacity() -> None:
    log_upper = Fraction(134, 25)
    # More than (34/41)W - 92 primary sites before rounding the split.
    # Compare one third with (W/40+r)log_2(41) for all r >= 385.
    coefficient = (Fraction(34, 123) - log_upper/40)*Fraction(1600, 41)
    slope = coefficient - log_upper
    intercept = 8*coefficient + Fraction(92, 3) + 1
    assert slope == Fraction(24958, 126075) and slope > 0
    assert (intercept // slope) + 1 == 385
    assert 40*(385-8) >= PRIME**2

    equal, near_equal, asymmetric, single_palette, contiguous = [], [], [], [], []
    for r in range(12, 385):
        width = fine_width(r)
        total = primary_sites(width)
        full = factorial_valuation(width-1) + r
        coarse = full - final_digits(width)
        # 41^k is odd and greater than 1, so bit_length is the
        # least number of binary choices with 2^bits > 41^k.
        assert 0 < coarse < full
        a = (PRIME**coarse).bit_length()
        b = (PRIME**full).bit_length()
        assert a < b
        if total < 3*b:
            equal.append(r)
            if not contiguous_capacity(width, r, a):
                contiguous.append(r)
        if total < 3*b-1:
            near_equal.append(r)
        if total < a+2*b:
            asymmetric.append(r)
        if total < a+b:
            single_palette.append(r)
    assert equal == [*range(12, 160), *range(178, 185)]
    assert near_equal == [*range(12, 160), *range(178, 185)]
    assert asymmetric == [*range(12, 128), *range(132, 135), *range(136, 153)]
    assert not single_palette
    assert contiguous == [*range(15, 36)]
    previous = fine_width(14)
    for r in range(15, 46):
        width = max(fine_width(r), min(r+1, 36)*PRIME)
        depth = factorial_valuation(width-1)
        assert previous <= width <= 50*r and depth <= r
        assert contiguous_capacity(width, r, (PRIME**(depth+r-final_digits(width))).bit_length())
        previous = width
    assert previous == fine_width(45)
    print("Three full-modulus budgets: nominal capacity failures at 12–159 and 178–184.")
    print("Two full and one coarse budget: nominal failures at 12–127, 132–134, and 136–152.")
    print("One coarse and one full budget: no capacity failure from depth twelve.")
    print("Contiguous cuts with valuations removed: nominal failures at 15–35.")
    print("Padding depths 15–44 by min(r+1,36)·41 removes those nominal failures.")


def exceptions(width_function, last: int, joint: bool = False) -> list[int]:
    result = []
    for depth in range(12, last + 1):
        width = width_function(depth)
        digits = factorial_valuation(width - 1)
        required_digits = depth + (2 if joint else 1) * digits
        if 2 ** balanced_capacity(width) <= PRIME**required_digits:
            result.append(depth)
    return result


def check_linear_tail(width_coefficient: Fraction, first: int, joint: bool = False) -> None:
    log_upper = Fraction(134, 25)
    width_slope = Fraction(17, 41) - (2 if joint else 1) * log_upper / 40
    excess = width_slope * width_coefficient * (first - 8) - 47 - log_upper * first
    assert width_slope * width_coefficient > log_upper and excess > 0


def main() -> None:
    assert PRIME**25 < 2**134
    reservation = sum(Fraction(PRIME, PRIME**j) for j in range(2, 7))
    # Sum j*x^j for j >= 7, with x=1/41.
    x = Fraction(1, PRIME)
    reservation += 50 * x**7 * (7 - 6*x) / (1 - x)**2
    assert reservation < Fraction(1, 35)
    check_linear_tail(Fraction(20), 364)
    check_linear_tail(Fraction(1600, 41), 51)
    check_linear_tail(Fraction(1600, 41), 257, joint=True)

    raw_failures = exceptions(coarse_width, 363)
    assert raw_failures == [*range(12, 23), *range(86, 93)]
    assert not exceptions(fine_width, 50)
    joint_failures = exceptions(fine_width, 256, joint=True)
    assert joint_failures == [*range(12, 117), *range(136, 142)]
    print("Scalar capacity exceptions for the one-leading-digit cut: 12–22, 86–92.")
    print("The finer cut with the finite bridge has scalar capacity from depth twelve.")
    print("Joint capacity exceptions for the finer cut: 12–116, 136–141.")
    check_three_reservoir_capacity()
    for slope, first, expected in (
        (24, 83, [*range(25, 58), 59]),
        (30, 65, list(range(25, 33))),
        (36, 55, [25]),
    ):
        assert slope * (first - 8) >= PRIME**2
        check_linear_tail(Fraction(40 * slope, 41), first)
        actual = exceptions(lambda depth: fine_width(depth, slope), first - 1)
        assert actual == expected
        print(f"Slope {slope}: finite capacity failures {actual}; none from depth {first}.")


if __name__ == "__main__":
    main()
