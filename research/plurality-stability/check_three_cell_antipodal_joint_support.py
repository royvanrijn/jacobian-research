"""Directed replay of the exact radial-even joint-head support cover."""

import argparse
from fractions import Fraction
from itertools import product
import lzma
from pathlib import Path

from flint import arb, ctx

from check_three_cell_antipodal_centroid_reserve import first_tail
from check_three_cell_signed_contact_band import simplex_values


BANDS = (
    (Fraction(7, 8), Fraction(1391, 2000), Fraction(1, 30000), 875),
    (Fraction(879, 1000), Fraction(2789, 4000), Fraction(1, 10000000), 879),
)
COORDINATE_SCALE = 2**22
PRICE_SCALE = 2**25
ROOTS = tuple(
    tuple(COORDINATE_SCALE if i == j else 0 for j in range(5))
    for i in range(5)
)


def ball(value):
    return arb(value.numerator)/value.denominator


def direction(key, signs):
    a, b, d, x, y = (Fraction(v, COORDINATE_SCALE) for v in key)
    x *= signs[0]
    y *= signs[1]
    return (a+2*b+2*d, a+b+2*d, b+2*d, x, y, -x-y)


def inner(left, right):
    entries = [a*b for a, b in zip(left, right, strict=True)]
    return ball(sum(entries[:3])/3+sum(entries[3:]))


def coefficient_rows(point, price, rate):
    b0, b1 = (Fraction(v, PRICE_SCALE) for v in price)
    prices = (b0, b1, -b0-b1)
    pure = []
    binary = []
    for c, value, beta in zip(point[:3], point[3:], prices, strict=True):
        pure.append((rate*value, Fraction(0), beta-rate*value))
        binary.append((-rate*value/2, c, (rate*value-beta)/2))
    return pure+binary


def root_enclosures(rows, cutoff, factor):
    enclosures = []
    for i, current in enumerate(rows):
        for other in rows[:i]:
            a, b, c = (x-y for x, y in zip(current, other, strict=True))
            if a == 0 and b == 0:
                continue
            exact_discriminant = b == 0 and -4*a*c == 0
            is_affine = a == 0
            no_linear = b == 0
            a, b, c = ball(a), ball(b)*factor, ball(c)
            if no_linear:
                b = arb(0)
            if is_affine:
                if b.is_zero():
                    continue
                if b.contains(0):
                    raise ValueError("An affine coefficient has indeterminate sign")
                roots = (-c/b,)
            else:
                disc = b*b-4*a*c
                if disc < 0:
                    continue
                if exact_discriminant:
                    roots = (-b/(2*a),)
                else:
                    if not disc > 0:
                        raise ValueError("A discriminant has indeterminate sign")
                    root = disc.sqrt()
                    roots = ((-b-root)/(2*a), (-b+root)/(2*a))
            for root in roots:
                lo, hi = max(arb(0), root.lower()), min(cutoff, root.upper())
                if lo <= hi:
                    enclosures.append((lo, hi))
    enclosures.sort(key=lambda interval: interval[0])
    merged = []
    for lo, hi in enclosures:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    return merged


def tail_features(z):
    density = (-z*z).exp()
    return ((1+z*z)*density, z*density+arb.pi().sqrt()*z.erfc()/2, density)


def inner3(coeffs, features):
    return sum(x*y for x, y in zip(coeffs, features, strict=True))


def polynomial_value(coeffs, z):
    a, b, c = coeffs
    return (a*z+b)*z+c


def support_upper(point, price, rate):
    rows = coefficient_rows(point, price, rate)
    cutoff = arb(10)
    root_factor = 2*ball(rate).sqrt()/arb.pi()
    roots = root_enclosures(rows, cutoff, root_factor)
    rows = [(ball(a), root_factor*ball(b), ball(c)) for a, b, c in rows]
    # The monomials z², z, 1 are all nonnegative.
    envelope = tuple(max(c.upper() for c in col) for col in zip(*rows, strict=True))
    endpoints = []
    lower = arb(0)
    for lo, hi in roots:
        endpoints.extend(((lower, lo, False), (lo, hi, True)))
        lower = hi
    endpoints.append((lower, cutoff, False))

    integral = arb(0)
    left_tail = tail_features(arb(0))
    for lo, hi, uncertain in endpoints:
        if lo == hi:
            continue
        right_tail = tail_features(hi)
        features = [a-b for a, b in zip(left_tail, right_tail, strict=True)]
        if uncertain:
            integral += inner3(envelope, features)
        else:
            mid = (lo+hi)/2
            values = [polynomial_value(row, mid) for row in rows]
            best_lower = max(x.lower() for x in values)
            # On this interval all pair orders are constant. All possible
            # midpoint winners must remain in the candidate pool.
            integral += max(
                inner3(row, features).upper()
                for row, value in zip(rows, values, strict=True)
                if value.upper() >= best_lower
            )
        left_tail = right_tail

    # For z≥10, z≤z². Absolute coefficient maxima bound the tail.
    a, b, c = (max(entry.abs_upper() for entry in col)
               for col in zip(*rows, strict=True))
    return (integral+(a+b)*left_tail[0]+c*left_tail[2]).upper()


def check_cone(tree, prices, signs, rate, cap):
    cache = {}

    def props(key):
        if key not in cache:
            point = direction(key, signs)
            norm = inner(point, point).sqrt()
            if key not in prices:
                raise ValueError("The cover references a missing price")
            upper = support_upper(point, prices[key], rate)/norm
            cache[key] = point, norm, upper.upper()
        return cache[key]

    def visit(vertices):
        marker = next(nodes)
        if marker == ".":
            corners = [props(key) for key in vertices]
            support = max(c[2] for c in corners)
            sums = [
                sum(inner(x, y)/(nx*ny) for y, ny, _ in corners)
                for x, nx, _ in corners
            ]
            center_norm = sum(sums).sqrt()
            center_floor = min((z/center_norm).lower() for z in sums)
            if not (center_floor > 0 and support < ball(cap)*center_floor):
                raise ValueError(f"Uncovered cone at {signs}: {support/center_floor}")
            return 1, (support/center_floor).upper()

        i, j = divmod(ord(marker)-ord("A"), 5)
        if not (0 <= j < i < 5):
            raise ValueError("Invalid split")
        summed = tuple(x+y for x, y in zip(vertices[i], vertices[j], strict=True))
        if any(value % 2 for value in summed):
            raise ValueError("Inexact split")
        mid = tuple(value//2 for value in summed)
        left = list(vertices)
        right = list(vertices)
        left[i] = mid
        right[j] = mid
        n0, high0 = visit(left)
        n1, high1 = visit(right)
        return n0+n1, max(high0, high1)

    nodes = iter(tree)
    leaves, upper = visit(ROOTS)
    if next(nodes, None) is not None or cache.keys() != prices.keys():
        raise ValueError("Unused tree or witness entries")
    return leaves, len(cache), upper


def check_record(path, rate, cap):
    cones = []
    with lzma.open(path, "rt") as source:
        for signs in product((-1, 1), repeat=2):
            x, y, count, tree = source.readline().split()
            if (int(x), int(y)) != signs:
                raise ValueError("Wrong orthant")
            prices = {}
            for _ in range(int(count)):
                *key, p0, p1 = map(int, source.readline().split())
                if len(key) != 5 or sum(key) != COORDINATE_SCALE or min(key) < 0:
                    raise ValueError("Invalid direction")
                if tuple(key) in prices:
                    raise ValueError("Duplicate direction")
                prices[tuple(key)] = p0, p1
            cones.append(check_cone(tree, prices, signs, rate, cap))
        if source.read():
            raise ValueError("Unexpected trailing witness data")
    return cones


def check_band(rate, cap, defect, path):
    for signs, (leaves, count, upper) in zip(
        product((-1, 1), repeat=2), check_record(path, rate, cap), strict=True,
    ):
        print(rate, signs, "leaves", leaves, "vertices", count, "upper", upper)

    r = ball(rate)
    stability, slope, _ = simplex_values(rate)
    contact_floor = 3*(stability-arb(1)/3)-r*slope
    # The radial caps on 2W1+rW2 decrease as the right endpoint decreases.
    # Concavity of the contact floor divided by r reduces its own lower
    # enclosure to the endpoint values.
    if not 9/(4*arb.pi()) > contact_floor/r:
        raise ValueError("The zero-correlation endpoint governs the contact floor")

    q = 4*defect
    changed = ball(2*q)
    if not changed < (-arb(2)).exp():
        raise ValueError("The quadratic tail formula is outside its small-mass range")
    first = arb(2).sqrt()*(first_tail(q)+first_tail(2*q)/arb.pi())
    second = -arb(2).sqrt()*changed*changed.log()
    error = (2*r*first**2+r*r*(second**2+ball(defect))).sqrt()
    margin = contact_floor-(ball(cap)+error)**2
    if not margin > 0:
        raise ValueError("The support cover does not exclude the claimed parity class")
    print(rate, "parity reserve", defect, "margin", margin)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt-dir", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    ctx.prec = 128
    for rate, cap, defect, tag in BANDS:
        path = args.receipt_dir / f"three_cell_antipodal_joint_support_{tag}_verification.txt.xz"
        check_band(rate, cap, defect, path)


if __name__ == "__main__":
    main()
