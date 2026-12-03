"""Replay a joint Hermite-head support cover for arbitrary lattice-width slices."""

import argparse
from fractions import Fraction
from itertools import product
import lzma
from pathlib import Path
from functools import lru_cache

from flint import arb, ctx

from check_three_cell_antipodal_centroid_reserve import first_tail
from check_three_cell_antipodal_joint_support import (
    ball, inner3, polynomial_value, tail_features,
)
from check_three_cell_signed_contact_band import simplex_values


RATE = Fraction(7, 8)
SUPPORT_CAP = Fraction(699, 1000)
WIDTH_RESERVE = Fraction(1, 20000)
COORDINATE_SCALE = 2**40
PRICE_SCALE = 2**25
COVECTOR_SCALE = 2**30
DIMENSION = 8
LABELS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
ROOTS = tuple(
    tuple(COORDINATE_SCALE if i == j else 0 for j in range(DIMENSION))
    for i in range(DIMENSION)
)


def direction(key, signs):
    a, b, d, p, q, v, x, y = (Fraction(z, COORDINATE_SCALE) for z in key)
    x *= signs[0]
    y *= signs[1]
    return (a+2*b+2*d, a+b+2*d, b+2*d, p+q, p+v, q+v, x, y, -x-y)


def inner(left, right):
    entries = [a*b for a, b in zip(left, right, strict=True)]
    return ball(sum(entries[:6])/3+sum(entries[6:]))


def coefficients(point, price):
    b0, b1 = (Fraction(z, PRICE_SCALE) for z in price)
    prices = (b0, b1, -b0-b1)
    pure = []
    lower = []
    upper = []
    switches = []
    for c, k, value, beta in zip(
        point[:3], point[3:6], point[6:], prices, strict=True,
    ):
        a = RATE*value
        pure.append((a, 0, 0, beta-a, 0))
        lower.append((-a/2, 0, c, (a-beta)/2, 0))
        if k:
            switch = ball(c/k)/ball(RATE).sqrt()
            if switch.lower() <= 10:
                switches.append(switch)
                upper.append((-a/2, RATE*k, 0, (a-beta)/2, c*c/k))
                continue
        switches.append(None)
        upper.append(None)
    return pure, lower, upper, switches


def evaluate(row):
    a0, a1, b0, c0, c1 = row
    inverse_pi = 1/arb.pi()
    return (
        ball(a0)+ball(a1)*inverse_pi,
        2*ball(RATE).sqrt()*inverse_pi*ball(b0),
        ball(c0)+ball(c1)*inverse_pi,
    )


def pair_roots(current, other):
    diff = tuple(a-b for a, b in zip(current, other, strict=True))
    a0, a1, b0, c0, c1 = diff
    if a0 == a1 == b0 == 0:
        return ()
    a, b, c = evaluate(diff)
    if a0 == a1 == 0:
        if b.contains(0):
            raise ValueError("An affine coefficient has indeterminate sign")
        return (-c/b,)
    if a.contains(0):
        raise ValueError("A quadratic coefficient has indeterminate sign")
    disc = b*b-4*a*c
    if disc < 0:
        return ()
    # The discriminant times π² has three rational coefficients.
    if RATE*b0*b0 == a1*c1 and a0*c1+a1*c0 == a0*c0 == 0:
        return (-b/(2*a),)
    if not disc > 0:
        raise ValueError("A discriminant has indeterminate sign")
    root = disc.sqrt()
    return ((-b-root)/(2*a), (-b+root)/(2*a))


def partition_interval(rows, switches):
    roots = [z for z in switches if z is not None]
    for i, current in enumerate(rows):
        for other in rows[:i]:
            roots.extend(pair_roots(current, other))
    intervals = []
    for root in roots:
        lo, hi = max(arb(0), root.lower()), min(arb(10), root.upper())
        if lo <= hi:
            intervals.append((lo, hi))
    intervals.sort(key=lambda interval: interval[0])
    merged = []
    for lo, hi in intervals:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    left = arb(0)
    for lo, hi in merged:
        if left < lo:
            yield left, lo, False
        if lo < hi:
            yield lo, hi, True
        left = hi
    if left < 10:
        yield left, arb(10), False


def support_upper(point, price):
    pure, lower, upper, switches = coefficients(point, price)
    rows = [*pure, *lower, *(r for r in upper if r is not None)]
    analytic = [evaluate(r) for r in rows]
    envelope = tuple(max(c.upper() for c in col) for col in zip(*analytic, strict=True))
    pure_values = [evaluate(r) for r in pure]
    lower_values = [evaluate(r) for r in lower]
    upper_values = [evaluate(r) if r is not None else None for r in upper]

    integral = arb(0)
    left_tail = tail_features(arb(0))
    for lo, hi, uncertain in partition_interval(rows, switches):
        right_tail = tail_features(hi)
        features = [a-b for a, b in zip(left_tail, right_tail, strict=True)]
        if uncertain:
            integral += inner3(envelope, features)
        else:
            mid = (lo+hi)/2
            active = list(pure_values)
            for i, switch in enumerate(switches):
                if switch is None or mid < switch:
                    active.append(lower_values[i])
                elif mid > switch:
                    active.append(upper_values[i])
                else:
                    # Both formulas enclose any winner in this case.
                    active.extend((lower_values[i], upper_values[i]))
            values = [polynomial_value(row, mid) for row in active]
            best_lower = max(x.lower() for x in values)
            integral += max(
                inner3(row, features).upper()
                for row, value in zip(active, values, strict=True)
                if value.upper() >= best_lower
            )
        left_tail = right_tail

    # For any t, max_s (a s+b(1-s²)) ≤ a+b with a,b≥0.
    # This dominates both binary branches, including discarded late switches.
    a = max(ball(RATE*v).abs_upper() for v in point[6:])
    b = 2*ball(RATE).sqrt()*ball(max(point[:3]))/arb.pi()
    c = max(z.abs_upper() for z in (evaluate(row)[2] for row in pure+lower))
    k = ball(RATE*max(point[3:6]))/arb.pi()
    return (integral+(a+b+k)*left_tail[0]+c*left_tail[2]).upper()


def check_cone(tree, prices, witnesses, signs):
    cache = {}

    def props(key):
        if key not in cache:
            point = direction(key, signs)
            norm = inner(point, point).sqrt()
            if key not in prices:
                raise ValueError("The cover references a missing price")
            upper = support_upper(point, prices[key])/norm
            cache[key] = point, norm, upper.upper()
        return cache[key]

    @lru_cache(maxsize=None)
    def normalized_inner(left, right):
        x, nx, _ = props(left)
        y, ny, _ = props(right)
        return inner(x, y)/(nx*ny)

    def visit(vertices):
        marker = next(nodes)
        if marker == ".":
            raw = next(covectors)
            if len(raw) != DIMENSION or min(raw) < 0:
                raise ValueError("Invalid primal covector")
            coeffs = tuple(arb(z)/COVECTOR_SCALE for z in raw)
            response = [arb(0) for _ in vertices]
            for i, left in enumerate(vertices):
                response[i] += coeffs[i]
                for j, right in enumerate(vertices[:i]):
                    pair = normalized_inner(min(left, right), max(left, right))
                    response[i] += coeffs[j]*pair
                    response[j] += coeffs[i]*pair
            if any(not value > props(key)[2]
                   for key, value in zip(vertices, response, strict=True)):
                raise ValueError(f"A primal covector misses a support at {signs}")
            norm_squared = sum(a*b for a, b in zip(coeffs, response, strict=True))
            if not norm_squared < ball(SUPPORT_CAP)**2:
                raise ValueError(f"The support cover exceeds its cap at {signs}")
            return 1, norm_squared.upper()

        i, j = divmod(LABELS.index(marker), DIMENSION)
        if not (0 <= j < i < DIMENSION):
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
    covectors = iter(witnesses)
    leaves, upper = visit(ROOTS)
    if (next(nodes, None) is not None or cache.keys() != prices.keys()
            or next(covectors, None) is not None):
        raise ValueError("Unused tree or witness entries")
    return leaves, len(cache), upper.sqrt().upper()


def check_record(path):
    with lzma.open(path, "rt") as source:
        for signs in product((-1, 1), repeat=2):
            x, y, count, tree = source.readline().split()
            if (int(x), int(y)) != signs:
                raise ValueError("Wrong orthant")
            prices = {}
            for _ in range(int(count)):
                *key, p0, p1 = map(int, source.readline().split())
                if (len(key) != DIMENSION or sum(key) != COORDINATE_SCALE
                        or min(key) < 0):
                    raise ValueError("Invalid direction")
                if tuple(key) in prices:
                    raise ValueError("Duplicate direction")
                prices[tuple(key)] = p0, p1
            witnesses = [
                tuple(map(int, source.readline().split())) for _ in range(tree.count("."))
            ]
            leaves, count, upper = check_cone(tree, prices, witnesses, signs)
            print(signs, "leaves", leaves, "prices", count, "upper", upper, flush=True)
        if source.read():
            raise ValueError("Unexpected trailing witness data")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=Path(__file__).with_name(
        "three_cell_width_lattice_joint_support_verification.txt.xz"))
    args = parser.parse_args()
    ctx.prec = 128
    check_record(args.receipt)

    r = ball(RATE)
    stability, slope, _ = simplex_values(RATE)
    contact_floor = 3*(stability-arb(1)/3)-r*slope
    if not 9/(4*arb.pi()) > contact_floor/r:
        raise ValueError("The zero-correlation endpoint governs the contact floor")

    mass = 2*WIDTH_RESERVE
    changed = ball(mass)
    linear = arb(2).sqrt()*first_tail(mass)
    quadratic = arb(2).sqrt()*changed*(arb(2).sqrt()*(1-changed.log())+1)
    error = (2*r*linear**2+r*r*quadratic**2).sqrt()
    margin = contact_floor-(ball(SUPPORT_CAP)+error)**2
    if not margin > 0:
        raise ValueError("The support cover misses the claimed width reserve")
    print("Width reserve", WIDTH_RESERVE, "contact margin", margin)


if __name__ == "__main__":
    main()
