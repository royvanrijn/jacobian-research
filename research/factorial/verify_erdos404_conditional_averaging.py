#!/usr/bin/env python3
"""Replay conditional averaging with exact integer cyclic convolution."""

import argparse
from fractions import Fraction
from itertools import accumulate
from math import isqrt, prod
import subprocess


CASES = (
    "101-one", "101-short", "257-one", "257-short", "101-two",
    "41-three", "41-three-fine", "257-two", "257-two-sparse", "257-two-anchor",
    "257-two-coarse", "257-two-sixteen",
)
# These intervals retain eight decimal places, rounded to the nearest.
EXPECTED = {
    "101-one": 137512924, "101-short": 109900745,
    "257-one": 109639653, "257-short": 104341341,
}


def cyclic(left, right):
    """Multiply nonnegative coefficient vectors modulo X^n - 1."""
    n = len(left)
    bound = sum(left) * sum(right)
    if not bound:
        return [0] * n
    width = (bound.bit_length() + 7) // 8
    a = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in left), "little")
    b = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in right), "little")
    digits = memoryview((a * b).to_bytes((2 * n - 1) * width, "little"))
    result = [0] * n
    for i in range(2 * n - 1):
        result[i % n] += int.from_bytes(digits[i * width:(i + 1) * width], "little")
    return result


def compare_sum(groups, target):
    """Return whether sum of (numerator, denominator) pairs exceeds target."""
    num, den = 0, 1
    for numerator, denominator in groups:
        num = num * denominator + numerator * den
        den *= denominator
    return num * target.denominator > target.numerator * den


def read_case(binary, case):
    with subprocess.Popen([binary, case], stdout=subprocess.PIPE, text=True) as process:
        name, prime, coarse, high, groups = process.stdout.readline().split()
        if name != case:
            raise ValueError(f"received {name} for {case}")
        prime, coarse, high, groups = map(int, (prime, coarse, high, groups))
        masses, excesses, max_fibres, sites = [], [], [], []
        for _ in range(groups):
            *layers, retained = map(int, process.stdout.readline().split())
            records = [tuple(map(int, process.stdout.readline().split()))
                       for _ in range(coarse)]
            mass, excess, fibres = map(list, zip(*records))
            if sum(isqrt(x) for x in mass) != retained or not retained:
                raise ValueError("lost masks in the coarse count")
            if any(x < 0 for x in excess):
                raise ValueError("negative conditional collision excess")
            masses.append(mass)
            excesses.append(excess)
            max_fibres.append(max(fibres))
            sites.append(layers)
        if process.stdout.read() or process.wait():
            raise ValueError("counts did not terminate correctly")
    return prime, high, masses, excesses, max_fibres, sites


def check(binary, case):
    prime, high, masses, excesses, max_fibres, sites = read_case(binary, case)
    groups, coarse = len(masses), len(masses[0])
    identity = [1] + [0] * (coarse - 1)
    prefix = list(accumulate(masses, cyclic, initial=identity))
    suffix = list(accumulate(reversed(masses), cyclic, initial=identity))[::-1]
    weight = prefix[-1]
    threshold = Fraction(prime + groups - 2, prime)
    excess_profiles, deviations, ratios, flattening_scores = [], [], [], []
    for i in range(groups):
        remainder = cyclic(prefix[i], suffix[i + 1])
        total = sum(remainder)
        if total * sum(masses[i]) != sum(weight):
            raise ValueError("convolution did not conserve mass")
        eps = Fraction(max(abs(coarse * count - total) for count in remainder), total)
        excess_profiles.append(cyclic(remainder, excesses[i]))
        deviations.append(eps)
        delta = Fraction(sum(excesses[i]), sum(masses[i]))
        ratios.append(1 + delta)
        if min(remainder) > 0:
            # min/max is the exact asymmetric substitute for (1-eps)/(1+eps).
            kappa = Fraction(max(remainder), min(remainder))
            flattening_scores.append(1 / (1 + kappa * delta))

    weakest = None
    worst_target = 0
    failed = 0
    for b, w in enumerate(weight):
        if not w:
            score = Fraction(0)
            failed += 1
        else:
            terms = [(w, w + row[b]) for row in excess_profiles]
            failed += not compare_sum(terms, threshold)
            denominator = prod(v for _, v in terms)
            score = Fraction(w * sum(denominator // v for _, v in terms), denominator)
        if weakest is None or score < weakest:
            weakest, worst_target = score, b

    if case in EXPECTED:
        if failed or abs(weakest * 10**8 - EXPECTED[case]) > Fraction(1, 2):
            raise ValueError(f"one-layer calibration changed: {case}")
    available = len(flattening_scores) == groups
    flat_score = f"{float(sum(flattening_scores)):.8f}" if available else "unavailable"
    print(f"{case}: P={coarse}, M={high}, layer counts={sites}")
    print(f"  min score {float(weakest):.8f} at {worst_target},"
          f" threshold {float(threshold):.8f}, targets failing {failed}/{coarse}")
    print(f"  max leave-one-out relative error {float(max(deviations)):.8e},"
          f" max normalized collision {float(max(ratios)):.8f},"
          f" flattening score {flat_score}")
    print(f"  support ceiling from individual maxima {sum(max_fibres)}/{high}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", help="compiled companion C++ counts checker")
    parser.add_argument("cases", nargs="+", help="experiment names or 'all'")
    args = parser.parse_args()
    for case in CASES if args.cases == ["all"] else args.cases:
        if case not in CASES:
            parser.error(f"unknown experiment: {case}")
        check(args.binary, case)


if __name__ == "__main__":
    main()
