#!/usr/bin/env python3
"""Exact Collatz--Wielandt certificates for the rank-k extension.

All displayed decimal vectors are interpreted as exact rational numbers.
The only irrational matrix factors are reciprocals of square roots of
positive integers; these are enclosed from above by rational numbers.
"""

from fractions import Fraction as Q
from math import isqrt


N = 20
ETA = Q(3, 5)
ETA3 = Q(5843, 10000)
DIGITS = 70


K3_VECTOR = (
    "1.000000000000",
    "0.256858556823",
    "0.097396033098",
    "0.043379992735",
    "0.020897660126",
    "0.010513466380",
    "0.005433117499",
    "0.002859305346",
    "0.001524852414",
    "0.000821489732",
    "0.000446145076",
    "0.000243896114",
    "0.000134063610",
    "0.000074033654",
    "0.000041046277",
    "0.000022835796",
    "0.000012742970",
    "0.000007129915",
    "0.000003998799",
    "0.000002247496",
)


V_VECTOR = (
    "1.000000000000",
    "0.235502283787",
    "0.084412886242",
    "0.036251000101",
    "0.017062434237",
    "0.008462067457",
    "0.004337666976",
    "0.002274532283",
    "0.001212712406",
    "0.000654921483",
    "0.000357321574",
    "0.000196590782",
    "0.000108918778",
    "0.000060704275",
    "0.000034005732",
    "0.000019134287",
    "0.000010808471",
    "0.000006126515",
    "0.000003483353",
    "0.000001985998",
)


Z_VECTOR = (
    "1.000000000000",
    "0.195759686570",
    "0.064856944384",
    "0.026690658790",
    "0.012232805093",
    "0.005957417255",
    "0.003013602699",
    "0.001564396228",
    "0.000827507987",
    "0.000444045497",
    "0.000240996163",
    "0.000132006969",
    "0.000072862879",
    "0.000040478067",
    "0.000022611648",
    "0.000012691740",
    "0.000007153611",
    "0.000004046971",
    "0.000002296977",
    "0.000001307540",
    "0.000000746272",
)


def decimal_fraction(value):
    return Q(value)


def reciprocal_sqrt_upper(n, digits=DIGITS):
    """Return a rational upper bound for 1/sqrt(n)."""
    denominator = 10**digits
    numerator = isqrt(denominator * denominator // n)
    if numerator * numerator * n < denominator * denominator:
        numerator += 1
    assert numerator * numerator * n >= denominator * denominator
    return Q(numerator, denominator)


def pochhammer_over_factorial(a, j):
    value = Q(1)
    for r in range(j):
        value *= (a + r) / (r + 1)
    return value


def c(j):
    return pochhammer_over_factorial(Q(1, 2), j)


def d(j):
    return pochhammer_over_factorial(Q(3, 2), j)


def s3_squared(j):
    return Q(1) / pochhammer_over_factorial(Q(3, 2), j) * Q(1)


def convolution_sum_k3(i, j):
    return sum((c(i - m) * c(j - m) for m in range(min(i, j) + 1)), Q(0))


def k3_entry_upper(i, j):
    diagonal = ETA3 ** (2 * i) if i == j else Q(0)
    radical = (1 - ETA3 * ETA3) * s3_squared(i) * s3_squared(j)
    off_diagonal = (
        Q(3, 2)
        * ETA3 ** (i + j - 1)
        * sqrt_upper(radical)
        * convolution_sum_k3(i, j)
    )
    return diagonal + off_diagonal


def convolution_sum(i, j):
    return sum(
        (c(i - m) * c(j - m) * d(m) for m in range(min(i, j) + 1)),
        Q(0),
    )


def v_entry_upper(i, j):
    # Indices i,j begin at 1.
    diagonal = ETA ** (2 * i) if i == j else Q(0)
    off_diagonal = (
        Q(16, 15)
        * ETA ** (i + j - 1)
        * reciprocal_sqrt_upper((i + 1) * (j + 1))
        * convolution_sum(i, j)
    )
    return diagonal + off_diagonal


def z_entry_upper(i, j):
    # Indices i,j begin at 0.
    diagonal = ETA ** (2 * i + 2) if i == j else Q(0)
    off_diagonal = (
        ETA ** (i + j + 1)
        * reciprocal_sqrt_upper((i + 1) * (j + 1))
        * convolution_sum(i, j)
    )
    return diagonal + off_diagonal


def collatz_ratios(indices, vector, entry):
    values = tuple(decimal_fraction(x) for x in vector)
    return tuple(
        sum((entry(i, j) * values[b] for b, j in enumerate(indices)), Q(0))
        / values[a]
        for a, i in enumerate(indices)
    )


def ceil_decimal(value, digits=12):
    scale = 10**digits
    numerator = (value.numerator * scale + value.denominator - 1) // value.denominator
    return f"{numerator // scale}.{numerator % scale:0{digits}d}"


def sqrt_upper(value, digits=DIGITS):
    """Return a rational upper bound for sqrt(value), value >= 0."""
    denominator = 10**digits
    target = value.numerator * denominator * denominator
    quotient, remainder = divmod(target, value.denominator)
    numerator = isqrt(quotient)
    if numerator * numerator * value.denominator < target:
        numerator += 1
    assert numerator * numerator * value.denominator >= target
    return Q(numerator, denominator)


def tail_v():
    r = ETA * ETA
    return (
        r**21 / (1 - r)
        + Q(16, 9) * r**21 * (22 - 21 * r) / (1 - r) ** 2
    )


def tail_z():
    r = ETA * ETA
    return (
        ETA**2 * r**21 / (1 - r)
        + ETA * r**21 * (22 - 21 * r) / (1 - r) ** 2
    )


def tail_k3():
    r = ETA3 * ETA3
    kappa = Q(3, 2) * sqrt_upper(1 - r) / ETA3
    return r**21 / (1 - r) + kappa * r**21 * (22 - 21 * r) / (1 - r) ** 2


def full_norm_bound(block_bound, tail):
    return block_bound + 2 * sqrt_upper(block_bound * tail) + tail


def print_certificate(name, indices, vector, entry, block_target, tail, full_target):
    ratios = collatz_ratios(indices, vector, entry)
    print(name)
    for index, ratio in zip(indices, ratios):
        print(f"{index:2d}  {ceil_decimal(ratio)}")
    maximum = max(ratios)
    assert maximum < block_target
    bound = full_norm_bound(block_target, tail)
    assert bound < full_target
    print("maximum ratio <", ceil_decimal(block_target))
    print("tail          <", ceil_decimal(tail))
    print("full norm     <", ceil_decimal(bound))
    print("claimed norm  <", ceil_decimal(full_target))
    print()


def main():
    print_certificate(
        "V_3 on the nonconstant block",
        range(1, N + 1),
        K3_VECTOR,
        k3_entry_upper,
        Q(986731, 1000000),
        tail_k3(),
        Q(987, 1000),
    )
    print_certificate(
        "V_4 on the nonconstant block",
        range(1, N + 1),
        V_VECTOR,
        v_entry_upper,
        Q(961, 1000),
        tail_v(),
        Q(962, 1000),
    )
    print_certificate(
        "Z on the full block",
        range(0, N + 1),
        Z_VECTOR,
        z_entry_upper,
        Q(98865, 100000),
        tail_z(),
        Q(989, 1000),
    )


if __name__ == "__main__":
    main()
