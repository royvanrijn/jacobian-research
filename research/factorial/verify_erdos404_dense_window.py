#!/usr/bin/env python3
"""Verify the finite parts of the two-family aligned-width capacity bounds."""

from fractions import Fraction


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


def balanced_capacity(width: int) -> int:
    assert width % PRIME == 0 and 3 * PRIME <= width < PRIME**3
    # At these widths only size-two interior windows have to be removed.
    # Each protects one whole layer and is disjoint from the final layer.
    interior = (width - 1) // PRIME**2
    return (35 * (width // PRIME - 1 - interior) - 57) // 2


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
