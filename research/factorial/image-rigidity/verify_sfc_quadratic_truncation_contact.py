#!/usr/bin/env python3
"""Replay the exact three-group quadratic-truncation contact certificate."""

from math import comb


def multiply(left, right):
    product = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            product[i + j] += a * b
    return product


def slice_in_y(order, k):
    """Return the coefficient of y^k in g_order with c set to one."""
    return [
        (-1) ** k * comb(order + j, j) * comb(j, k)
        * comb(3 * order - j - k, order - j - k)
        for j in range(k, order - k + 1)
    ]


def specialize_y(order):
    result = [0] * (order + 1)
    y_power = [1]
    for k in range(order // 2 + 1):
        for i, entry in enumerate(multiply(slice_in_y(order, k), y_power)):
            result[i] += entry
        y_power = multiply(y_power, [5, 5, 2])
    return result


def main():
    assert slice_in_y(2, 0) == [15, 15, 6]
    assert slice_in_y(2, 1) == [-3]
    assert specialize_y(2) == [0, 0, 0]
    third = specialize_y(3)
    fourth = specialize_y(4)
    assert third == [-56, -128, -86, -20]
    assert fourth == [-255, -900, -975, -450, -80]
    assert [entry % 3 for entry in third] == [1, 1, 1, 1]
    assert [entry % 3 for entry in fourth] == [0, 0, 0, 0, 1]
    assert sum(entry * (-1) ** i for i, entry in enumerate(third)) == 6
    assert third[0] == -56
    print("Three-group quadratic-truncation expansions and reductions passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks.")
    main()
