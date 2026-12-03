#!/usr/bin/env python3
"""Certify depth-sixteen Fourier witnesses and compare several allocations."""

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import factorial, gcd

from erdos404_certified_cyclic_fourier import atan_bracket, round_scaled


P = 257
WIDTH = 6 * P
ORDER = P**21
TERMINAL_ORDER = P**16
TERMINAL_NUMERATOR = 101740567466335849907307987949439837537
ANCHORS = {4, 9, 43, 115, 143, 165, 199, 211, 234}
SCALE = 1 << 640
TERMS = 64
ROOT_ERROR = 2 * TERMS + 4
AVERAGE_ERROR = 2 * P * (ROOT_ERROR + 3)


def factorial_products(parameter, width=WIDTH, order=ORDER):
    """Normalize the factorial weights by (N-width)! at N=p^16*parameter."""
    boundary = P**16 * parameter
    result = [1]
    for j in range(1, width):
        result.append(result[-1] * (boundary + j - width) % order)
    return result


def pi_midpoint():
    a, b = atan_bracket(5, 160)
    c, d = atan_bracket(239, 60)
    low, high = 16*a - 4*d, 16*b - 4*c
    midpoint = (low + high) / 2
    value = round_scaled(midpoint.numerator * SCALE, midpoint.denominator)
    if max(abs(value - low*SCALE), abs(value - high*SCALE)) >= 1:
        raise ValueError("Machin interval is too wide")
    if factorial(2 * TERMS) <= SCALE:
        raise ValueError("Taylor remainder exceeds one scale unit")
    return value


def root(residue, order, pi_scaled):
    """Both returned coordinates have absolute error at most ROOT_ERROR/SCALE."""
    quarter = (4*residue + order//2) // order
    theta = round_scaled(pi_scaled * (4*residue - quarter*order), 2*order)
    squared = round_scaled(theta * theta, SCALE)
    real_term, imag_term = SCALE, theta
    real, imag = real_term, imag_term
    for j in range(1, TERMS):
        real_term = round_scaled(-real_term*squared, SCALE * (2*j - 1) * (2*j))
        imag_term = round_scaled(-imag_term*squared, SCALE * (2*j) * (2*j + 1))
        real += real_term
        imag += imag_term
    # The angle is within pi/4 of this quadrant. Each Taylor term's
    # rounded recurrence has error <=2 units, plus the angle and tail errors.
    return ((real, imag), (-imag, real), (-real, -imag), (imag, -real))[quarter % 4]


def factor_bounds(real):
    """Enclose |(1 + chi)/2|^2 on the fixed-point scale."""
    lower = max(0, (SCALE + real - ROOT_ERROR) // 2)
    upper = min(SCALE, -(-(SCALE + real + ROOT_ERROR) // 2))
    return lower, upper


def fair_squared(roots):
    lo = hi = SCALE
    for real, _ in roots:
        a, b = factor_bounds(real)
        lo = lo * a // SCALE
        hi = -(-hi * b // SCALE)
    return lo, hi


def square_interval(center, radius):
    lo = max(0, abs(center) - radius)
    hi = abs(center) + radius
    return lo*lo, hi*hi


def adaptive_squared(roots, count):
    """Use normalized elementary symmetric coefficients of (1 + chi_j)/2."""
    a, b = [SCALE] + [0]*count, [0]*(count + 1)
    for j, (real, imag) in enumerate(roots, 1):
        x, y = round_scaled(SCALE + real, 2), round_scaled(imag, 2)
        for k in range(min(count, j), 0, -1):
            r = (j-k)*a[k]*SCALE + k*(x*a[k-1] - y*b[k-1])
            i = (j-k)*b[k]*SCALE + k*(x*b[k-1] + y*a[k-1])
            a[k], b[k] = round_scaled(r, j*SCALE), round_scaled(i, j*SCALE)
    # The exact update is a convex combination. If the previous error is
    # e, the new complex error is at most (1+d)e+d+1/SCALE, with
    # d=(ROOT_ERROR+2)/SCALE. For j<=p this gives the stated uniform radius.
    rlo, rhi = square_interval(a[count], AVERAGE_ERROR)
    ilo, ihi = square_interval(b[count], AVERAGE_ERROR)
    return (rlo + ilo) // SCALE, min(SCALE, -(-(rhi + ihi) // SCALE))


def interval(lo, hi):
    with localcontext() as context:
        context.prec = 12
        context.rounding = ROUND_FLOOR
        lower = Decimal(lo) / Decimal(SCALE)
        context.rounding = ROUND_CEILING
        upper = Decimal(hi) / Decimal(SCALE)
    return f"[{lower}, {upper}]"


def check_terminal(pi_scaled, parameter, weights):
    sites = weights[5*P + 169:]
    alias = gcd(ORDER, *sites)
    if len(sites) != 88 or alias != P**5:
        raise ValueError("incorrect terminal footprint or alias")
    # The trailing p-term ratios specialize modulo p^16. Only the common
    # embedding unit changes with the boundary. Rescale the witness by it.
    embedding = weights[5*P] // alias % TERMINAL_ORDER
    base = factorial_products(0)[5*P] // alias % TERMINAL_ORDER
    a = TERMINAL_NUMERATOR * base * pow(embedding, -1, TERMINAL_ORDER) % TERMINAL_ORDER
    if not a % P:
        raise ValueError("the terminal numerator is not primitive")
    roots = [root(a * (w // alias) % TERMINAL_ORDER, TERMINAL_ORDER, pi_scaled) for w in sites]
    factors = [factor_bounds(r) for r, _ in roots]
    energy_lo = len(sites)*SCALE - sum(b for _, b in factors)
    energy_hi = len(sites)*SCALE - sum(a for a, _ in factors)
    lo, hi = fair_squared(roots)
    if energy_hi >= 8*SCALE or lo*alias <= 81_000_000*SCALE:
        raise ValueError("terminal witness missed the asserted bounds")
    print(f"Terminal u={parameter}, primitive numerator {a}, alias {alias}")
    print("  phase energy", interval(energy_lo, energy_hi))
    print("  squared magnitude", interval(lo, hi))
    print("  mass of its primitive aliases", interval(lo*alias, hi*alias))


def calibrate(pi_scaled, weights):
    sites = [weights[j] for j in range(P) if j not in ANCHORS]
    count = 104
    if len(sites) != 248 or gcd(ORDER, *sites) != 1 or gcd(ORDER, *sites[:count]) != 1:
        raise ValueError("incorrect earliest-layer allocation or alias")
    fixed, adaptive, full = [], [], []
    for digit in range(P):
        a = 1 + digit*(ORDER // P)
        roots = [root(a*w % ORDER, ORDER, pi_scaled) for w in sites]
        fixed.append(fair_squared(roots[:count]))
        adaptive.append(adaptive_squared(roots, count))
        full.append(fair_squared(roots))
    print("Primitive row a=1+d*p^20, d=0,...,256. Both alias counts are one.")
    for label, law in (("fixed first 104 free sites", fixed), ("uniform 104-of-248 sites", adaptive),
                       ("all 248 sites with nine fixed anchors", full)):
        print(label)
        print("  minimum squared magnitude", interval(min(x for x, _ in law), min(y for _, y in law)))
        print("  maximum squared magnitude", interval(max(x for x, _ in law), max(y for _, y in law)))
        print("  partial primitive mass", interval(sum(x for x, _ in law), sum(y for _, y in law)))
    lower = sum(a1 < f0 for (a0, a1), (f0, f1) in zip(adaptive, fixed, strict=True))
    higher = sum(f1 < a0 for (a0, a1), (f0, f1) in zip(adaptive, fixed, strict=True))
    print(f"Adaptive magnitude strictly lower at {lower} frequencies and higher at {higher}.")
    if max(upper for _, upper in full) * P**20 * (P-1)**2 >= SCALE:
        raise ValueError("the 248-site law missed the one-digit pointwise threshold on the tested row")


def check_wide_witness(pi_scaled):
    width = 10*P
    order = P**25
    parameter = 77_845_938_229_076_950_718
    numerator = 1720785906052565905912263808544637873656532594042593490031954
    if not 0 < numerator < order or numerator % P == 0 or parameter % P == 0:
        raise ValueError("the wide witness is not primitive at an exact depth-sixteen boundary")
    weights = factorial_products(parameter, width, order)
    layers = []
    for layer in (0, 1):
        first = layer*P
        sites = [weights[first+j] for j in range(P) if j not in ANCHORS]
        if len(sites) != 248 or gcd(order, *sites) != P**layer:
            raise ValueError("incorrect wide witness valuation or allocation")
        layers.append([root(numerator*w % order, order, pi_scaled) for w in sites])
    factor = P**24 * (P-1)**2
    lo, hi = fair_squared(layers[0])
    if not 767*SCALE < factor*lo <= factor*hi < 768*SCALE:
        raise ValueError("the wide witness missed the asserted one-layer bounds")
    print("Width 2570, first layer, squared amplitude times threshold factor", interval(factor*lo, factor*hi))
    _, second_hi = fair_squared(layers[1])
    if second_hi * 10**153 >= SCALE:
        raise ValueError("the independent second layer missed the asserted upper bound")
    # Multiply the scaled intervals before rounding to keep the extra precision.
    if hi * second_hi * factor * 10**150 >= SCALE**2:
        raise ValueError("the second layer did not suppress the matched frequency")
    print("First two layers, scaled squared amplitude < 1e-150 at the same frequency.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parameter", type=int, default=0,
                        help="boundary parameter; zero denotes N divisible by p^21")
    parser.add_argument("--calibrate", action="store_true", help="compare the 104-site laws")
    args = parser.parse_args()
    pi_scaled = pi_midpoint()
    weights = factorial_products(args.parameter)
    check_terminal(pi_scaled, args.parameter, weights)
    check_wide_witness(pi_scaled)
    if args.calibrate:
        calibrate(pi_scaled, weights)
