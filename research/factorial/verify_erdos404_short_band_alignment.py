#!/usr/bin/env python3
"""Replay primitive phase alignment in a short actual factorial band."""

from fractions import Fraction


P = 257
R = 2048
X = 512


def factorial_valuation(n):
    value = 0
    while n:
        n //= P
        value += n
    return value


def center(value):
    return value - (value + Fraction(1, 2)) // 1


def aligned_numerator(boundary_parameter, prefix_length):
    exponent = factorial_valuation(2 * X)
    guard = P**exponent
    modulus = guard * P**R
    residue = 1 + P ** (prefix_length - 1)
    spacing = P ** max(exponent, prefix_length)

    constants = [1]
    slopes = [0]
    for distance in range(2 * X, X, -1):
        slopes.append((constants[-1] - distance * slopes[-1]) % guard)
        constants.append((-distance * constants[-1]) % guard)
    shifts = [Fraction(residue * boundary_parameter * b % guard, guard) for b in slopes]

    phase = Fraction(0)
    for j in range(X - 1, -1, -1):
        distance = 2 * X - j
        phase = -center(phase - shifts[j + 1] - distance * shifts[j]) / distance
    numerator = residue + spacing * round((modulus * phase - residue) / spacing)
    assert numerator % P != 0
    assert (numerator - residue) % P**prefix_length == 0
    return numerator % modulus, modulus


def replay(boundary_parameter, prefix_length):
    boundary = P**R * boundary_parameter
    numerator, modulus = aligned_numerator(boundary_parameter, prefix_length)
    value = 1
    abs_sum = 0
    square_sum = 0
    for distance in range(2 * X, X - 1, -1):
        residue = numerator * value % modulus
        distance_to_integer = min(residue, modulus - residue)
        abs_sum += distance_to_integer
        square_sum += distance_to_integer**2
        value = value * (boundary - distance) % modulus
    assert 8 * abs_sum < 3 * modulus
    assert 2 * X * square_sum < modulus**2
    print(f"parameter={boundary_parameter}, prefix={prefix_length}: exact phase-arc bound passed")


if __name__ == "__main__":
    assert (2 * X) ** X <= P ** (R // 2)
    for parameter in (0, 1, 2, P, P + 1):
        for prefix in (1, 32, 256):
            replay(parameter, prefix)
