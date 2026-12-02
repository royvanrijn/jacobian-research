"""Certify continuous angular separation on the 13 frozen terminal-15 cores."""

import json
from fractions import Fraction
from itertools import combinations
from math import comb, factorial
from pathlib import Path

from flint import acb, acb_poly, arb, ctx, fmpq

PRECISION = 160
TAYLOR_ORDER = 8
EXPECTED_CORE_COUNT = 13
MAX_DEPTH = 24


def ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def normalized_coefficients(core, degree):
    coefficients = []
    for index in range(degree + 1):
        coefficient = comb(degree, index)
        for left, right in core:
            coefficient *= factorial((degree - index) * left + index * right)
        coefficients.append(coefficient)
    dilation = (arb(coefficients[0]) / arb(coefficients[-1])).root(degree)
    normalized = tuple(
        arb(fmpq(value, coefficients[0])) * dilation**index
        for index, value in enumerate(coefficients)
    )
    exponents = tuple(arb(fmpq(-k * (degree - k), 2 * degree)) for k in range(degree + 1))
    return normalized, exponents


def strength_taylor(data, midpoint):
    coefficients, exponents = data
    values = tuple(a * (c * midpoint).exp() for a, c in zip(coefficients, exponents, strict=True))
    taylor = []
    for order in range(TAYLOR_ORDER + 1):
        taylor.append(acb_poly(list(values)))
        values = tuple(v * c / (order + 1) for v, c in zip(values, exponents, strict=True))
    return taylor


def root_disks(data, midpoint, half_width, coefficient_error):
    """Enclose all roots for this strength interval and relative coefficient box."""
    taylor = strength_taylor(data, midpoint)
    try:
        # Use the finder only to choose centers. Rouché verifies the disks below.
        roots = taylor[0].roots(tol=arb(2) ** (-PRECISION // 2), maxprec=PRECISION)
    except ValueError:
        return None
    if len(roots) != len(data[0]) - 1:
        return None

    strength_factor = tuple((abs(c) * half_width).exp() for c in data[1])
    remainder = tuple(
        (abs(taylor[-1][k]) * half_width**TAYLOR_ORDER +
         abs(taylor[0][k]) * coefficient_error) * factor
        for k, factor in enumerate(strength_factor)
    )
    derivatives = []
    for order, polynomial in enumerate(taylor[:-1]):
        scaled = polynomial * half_width**order
        row = []
        for index in range(polynomial.degree() + 1):
            row.append(scaled)
            scaled = scaled.derivative() * (arb(1) / (index + 1))
        derivatives.append(row)

    disks = []
    for root in roots:
        center = root.mid()
        if root.imag.contains(0):
            center = acb(root.real.mid())
        first = abs(derivatives[0][1](center))
        if not first > 0:
            return None
        rest = [[abs(polynomial(center)) for polynomial in row] for row in derivatives]
        rest[0][1] = arb(0)
        # A stationary root may have no first-order strength displacement.
        # Seed the radius with the independent coefficient error as well.
        at_center = sum(value * abs(center)**k for k, value in enumerate(remainder))
        initial_error = rest[0][0] + rest[1][0] + at_center
        radius = (2 * initial_error / first + arb(2) ** (-PRECISION // 3)).upper()

        for _ in range(3):
            modulus = abs(center) + radius
            bound = sum(value * modulus**k for k, value in enumerate(remainder))
            bound += sum(value * radius**k for row in rest for k, value in enumerate(row))
            if first * radius > bound:
                disks.append((center, radius))
                break
            radius *= 2
        else:
            return None

    if any(not abs(x - y) > r + s for (x, r), (y, s) in combinations(disks, 2)):
        return None
    if any(not x.imag.is_zero() and not abs(x.imag) > r for x, r in disks):
        return None
    return [(x, radius) for x, radius in disks if x.imag > 0]


def angular_separation(lower, upper):
    if lower is None or upper is None or len(lower) != 7 or len(upper) != 7:
        return False
    return all(
        abs((x * y.conjugate()).imag) > abs(x) * s + abs(y) * r + r * s
        for x, r in lower for y, s in upper
    )


def cover(core):
    normalized = [normalized_coefficients(core, degree) for degree in (14, 15)]
    coefficient_error = (45 * arb(2) ** -80).expm1()
    pending = [(Fraction(0), Fraction(12), 0)]
    accepted = greatest_depth = 0
    while pending:
        left, right, depth = pending.pop()
        midpoint = (left + right) / 2
        half_width = ball((right - left) / 2)
        disks = [
            root_disks(data, ball(midpoint), half_width, coefficient_error)
            for data in normalized
        ]
        if angular_separation(*disks):
            accepted += 1
            greatest_depth = max(greatest_depth, depth)
        else:
            if depth >= MAX_DEPTH:
                raise RuntimeError(f"Uncertified interval [{left}, {right}] for {core}")
            pending.extend(((midpoint, right, depth + 1), (left, midpoint, depth + 1)))
    return accepted, greatest_depth


def main():
    ctx.prec = PRECISION
    input_path = Path(__file__).with_name("multivariate_tropical_sylvester_verification.json")
    targets = json.loads(input_path.read_text(encoding="utf-8"))["targets"]
    cores = list(dict.fromkeys(tuple(map(tuple, target["core"])) for target in targets))
    if len(targets) != 27 or len(cores) != EXPECTED_CORE_COUNT:
        raise ValueError("Unexpected frozen reference inputs")
    count = 0
    for core in cores:
        boxes, depth = cover(core)
        count += boxes
        print(f"{core}: {boxes} intervals, maximum depth {depth}", flush=True)
    print(f"Certified {count} intervals on {len(cores)} ordinary cores")


if __name__ == "__main__":
    main()
