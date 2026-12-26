#!/usr/bin/env python3
"""Replay the eight alphabets and rational constants of the sliding-level proof."""

from fractions import Fraction as Q

from verify_erdos404_mixed_taylor_layers import (
    ORDINARY_ANCHORS,
    PRIME as P,
    count_labels,
    weights_at_zero,
)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def verify_templates():
    require(P == 257, "wrong prime")
    reserved = {0, 1, P - 1, 4, 9, 43, 115, 143, 165, 199, 211, 234}
    require(ORDINARY_ANCHORS == reserved - {0, 1, P - 1}, "anchor list")
    available = [i for i in range(P) if i not in reserved]
    used = set(reserved)
    weights = weights_at_zero()
    for part in range(8):
        sites = available[part::8][:29]
        require(len(set(sites)) == 29 and used.isdisjoint(sites), "site collision")
        used.update(sites)
        size = count_labels(weights[i] for i in sites)
        require(size == P**3, (sites, size))
        print(f"Template {part + 1} attains {size:,} labels on {len(sites)} sites.")


def verify_constants():
    theta = Q(1, P) + Q(1, P - 1)
    beta = Q(21, 64)
    require(theta < Q(1, 128) and 1 - 2 * theta > 3 * beta, "profile exponent")
    require(1 - beta == Q(43, 64), "total cost exponent")
    require(max(1 - beta / 4, 1 - beta + Q(1, 4)) <= Q(59, 64), "bad length")
    # Upper bound sum_{j>=3} (U_j/p^j + p^(2-j)), using sqrt(p)>16.
    unsafe = sum(Q(j, P ** (j - 1)) for j in range(3, 19))
    unsafe += Q(1, 16**19) / (1 - Q(1, 16)) + Q(1, P - 1)
    require(unsafe < Q(1, 100), "unsafe cuts")
    require(P > 4**4 and beta > Q(1, 4), "geometric majorant")
    x = Q(1, 4)
    tail = x**P * ((P + 1) / (1 - x) + x / (1 - x) ** 2)
    require(32 * P**4 * tail < Q(1, 10000), "short precision mean")
    require(Q(1, 2) - Q(1, 100) - Q(16, 10000) > Q(1, 4), "cut fraction")
    print("Rational profile, cut and exponent bounds pass.")


if __name__ == "__main__":
    verify_templates()
    verify_constants()
