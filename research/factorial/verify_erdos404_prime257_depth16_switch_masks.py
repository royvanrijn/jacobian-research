#!/usr/bin/env python3
"""Audit two depth-sixteen switch pairs with the full factorial recurrence."""

import argparse
from pathlib import Path
import re


P = 257
WIDTH = 6 * P
MODULUS = P**21
GUARD = P**13
BOUNDARY = P**16
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}
RESERVED = ANCHORS | set(range(P, 5*P + 169))
MASK_FILE = Path(__file__).with_name("erdos404_prime257_depth16_switch_u0.txt")
PATTERN = re.compile(r"^([0-9a-f]{65}) ([0-9a-f]+) ([0-9a-f]+)\s+(\d+) (\d+) (\d+)$")


def polynomial_coefficients():
    result = [(1, 0)]
    for j in range(1, WIDTH):
        a, b = result[-1]
        factor = j - WIDTH
        result.append((a * factor % MODULUS, (a + b * factor) % MODULUS))
    return result


def offsets(mask, count, start):
    if mask >> count:
        raise ValueError(f"out-of-range mask {mask:x}")
    return {start + offset for offset in range(count) if (mask >> offset) & 1}


def decode(match, coefficients):
    e, left, right, value, slope, terminal_label = match.groups()
    earliest = offsets(int(e, 16), P, 0)
    terminal = offsets(int(left, 16), 44, 5*P + 169) | offsets(int(right, 16), 44, 5*P + 213)
    sites = earliest | terminal
    if sites & RESERVED:
        raise ValueError("mask overlaps an anchor, outer palette, or core layer")
    a = sum(coefficients[j][0] for j in sites) % MODULUS
    b = sum(coefficients[j][1] for j in sites) % P**5
    if a % GUARD or a // GUARD % P**7 != int(value) or b % P**4 != int(slope):
        raise ValueError("incorrect guard or affine coefficients")
    local, term = 0, 1
    for j in range(1, P):
        term = term * (j - P) % P**8
        if 5*P + j in terminal:
            local += term
    if local % P**8 != int(terminal_label) * P**5:
        raise ValueError("terminal mask disagrees with catalogue label")
    return sites, a // GUARD, b


def check_literal(option, parameters):
    sites, a, b = option
    for u in parameters:
        w = 1
        actual = int(0 in sites)
        for j in range(1, WIDTH):
            w = w * (BOUNDARY * u + j - WIDTH) % MODULUS
            if j in sites:
                actual += w
        if actual % MODULUS != GUARD * ((a + P**3 * u * b) % P**8):
            raise ValueError("literal factorial value disagrees with affine formula")


def audit(lines, u):
    coefficients = polynomial_coefficients()
    matches = [PATTERN.fullmatch(line) for line in lines]
    if len(matches) != 4 or any(match is None for match in matches):
        raise ValueError("expected exactly four physical options")
    options = [decode(match, coefficients) for match in matches]
    bad_digits = set()
    for first, second in zip(options[::2], options[1::2], strict=True):
        da = (first[1] - second[1]) % P**8
        db = (first[2] - second[2]) % P**5
        value = (da + P**3 * u * db) % P**8
        if value % P**6:
            raise ValueError("pair fails the p^19 coarse guard")
        for option in (first, second):
            check_literal(option, {u, u + P**3, u + (P - 1) * P**3, u + P**4})
        high = value // P**6
        if db % P:
            forbidden = -high * pow(db, -1, P) % P
            bad_digits.add(forbidden)
        else:
            raise ValueError("expected a unit parameter slope in both switch differences")
        print(f"At u={u}: difference / p^19 = {high} + {db % P**2}t mod p^2, "
              f"for u+257^3*t. Forbidden next digit: {forbidden}.")
        print(f"Site counts earliest and terminal: "
              f"{[(sum(j<P for j in option[0]),sum(j>=5*P for j in option[0])) for option in (first,second)]}")
    if len(bad_digits) != 2:
        raise ValueError("switches exclude the same next digit")
    print("Both switches together certify this whole parameter progression.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path, nargs="?", default=MASK_FILE)
    parser.add_argument("parameter", type=int, nargs="?", default=0)
    args = parser.parse_args()
    audit(args.masks.read_text().splitlines(), args.parameter)
