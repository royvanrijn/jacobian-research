#!/usr/bin/env python3
"""Verify grouped Cayley ray exclusions at terminal fifteen near the flat limit."""

from fractions import Fraction as Q

from verify_multivariate_terminal_thirteen_cayley import (
    GRID, I, Limits, ONE, ZERO, accurate_projection, bisect, interval,
    log_bounds, model, model_eval, rational, require, scalar, skew_model,
    strength_factor, transform_family,
)
from verify_multivariate_terminal_nine_shared_matched_light import exp_small


LOWER, UPPER = 14, 15
RATIO = Q(196, 195)
DISK = Q(3)
SLAB = Q(1, 1000)
RAY_SCALE = 100000
RAY_START = (119980, 108859, 97186, 87770, 77866, 69273, 60213, 52098, 43521, 35699, 27406, 19756, 11616)
RAY_END = (120056, 108921, 97232, 87808, 77895, 69295, 60230, 52111, 43531, 35706, 27412, 19759, 11618)
EXPECTED = {
    LOWER: (223, 23, 355, 69, 335, 74, 140, 30, 36, 5, 2, 1, 1),
    UPPER: (389, 40, 568, 135, 566, 137, 285, 75, 82, 17, 5, 1, 1),
}


def slab_limits():
    u = 1 - SLAB
    cap = (u**-2 - 1) / (LOWER - 1)
    rho = 1 + log_bounds(1 / (1 - cap / UPPER))[1] / log_bounds(1 + (LOWER - 1) * cap)[0]
    require(RATIO <= rho < 2, "outer-loss ratio")
    power = exp_small(-rational(RATIO) * interval(*log_bounds(1 / u)))
    r_lo = (1 - Q(power.hi, GRID)) / SLAB
    qmax = Q(int(10000 * SLAB * rho) + 2, 10000)
    require(Q((rational(SLAB).sqrt() * rational(rho).sqrt()).square().hi, GRID) < qmax,
            "upper deficit bound")
    return Limits(cap, (r_lo, rho), qmax, DISK, True)


def anchor_signs():
    for order in (LOWER, UPPER):
        reference = transform_family(order, 0, (Q(1),) * (order + 1))
        coefficients = tuple(value for _, value in model_eval(reference, ZERO, ZERO))
        sr = rational(RATIO).sqrt() if order == UPPER else ONE
        heights = (rational(DISK), *(scalar(b, RAY_SCALE) / sr for b in RAY_START), ZERO)
        prior = 0
        for index, height in enumerate(heights):
            x = height.square()
            value = ZERO
            for k in range(order, -1, -2):
                value = value * x + scalar((-1)**((k - order % 2) // 2)) * coefficients[k]
            sign = 1 if value.lo > 0 else -1 if value.hi < 0 else 0
            require(sign and (not index or (sign != prior) == (order == (UPPER if index % 2 else LOWER))),
                    ("Hermite anchor sign", order, index))
            prior = sign


def ray_cells(order, index, limits):
    cap = limits.cap
    cap_upper = LOWER * cap / (UPPER - cap)
    alpha = 1 + max((LOWER - 1) * cap / (2 + (LOWER - 1) * cap),
                    LOWER * cap_upper / (2 + LOWER * cap_upper))
    alpha = rational(alpha)
    ratio = interval(*limits.ratio)
    lam = interval(Q(0), SLAB).sqrt()
    strength = strength_factor(limits.qmax)
    skew_radius = strength**2 / 2
    pending = [(lam, interval(Q(0), DISK), ratio, None, 0)]
    count = 0
    while pending:
        lam, a, r, skew, depth = pending.pop()
        sr = r.sqrt() if order == UPPER else ONE
        scale = lam * sr
        p, q = lam.square(), scale.square()
        cutoff = (alpha * scale / (scalar(2) - alpha * q)).hi
        if a.lo > cutoff:
            continue
        a = I(a.lo, min(a.hi, cutoff))
        b = scalar(RAY_START[index], RAY_SCALE)
        b += p * rational(Q(RAY_END[index] - RAY_START[index], RAY_SCALE) / SLAB)
        b /= sr
        denom = ONE + q.square() * a.square() * b.square()
        x = a * (ONE + q * b.square()) / denom
        y = b * (ONE - q * a.square()) / denom
        if skew is None:
            base, groups, box, ok = model(order, scale.lo, scale.hi, strength, limits, index < 3)
        else:
            base, groups, box, ok = skew_model(order, scale.lo, scale.hi, strength, limits, index < 3, *skew)
        if not ok:
            require(depth < 34, ("scaled disk", order, index, lam.shown(), a.shown()))
            pending.extend((half, a, r, skew, depth + 1) for half in bisect(lam))
            continue
        if accurate_projection(order, x, y, base, groups, box):
            count += 1
            continue
        if skew is None and index % 2 == 0 and depth >= 11 and a.hi <= GRID // 5:
            pending.extend((lam, a, r, (skew_radius * Q(k, 4), skew_radius * Q(k + 1, 4)), depth)
                           for k in range(-4, 4))
            continue
        require(depth < 44, ("unresolved", order, index, lam.shown(), a.shown(), r.shown()))
        wl = 10 * (lam.hi - lam.lo)
        wa = a.hi - a.lo
        wr = 10 * (r.hi - r.lo) if order == UPPER else 0
        if wr > max(wl, wa):
            pending.extend((lam, a, half, skew, depth + 1) for half in bisect(r))
        elif wl > wa:
            pending.extend((half, a, r, skew, depth + 1) for half in bisect(lam))
        else:
            pending.extend((lam, half, r, skew, depth + 1) for half in bisect(a))
    return count


def main():
    limits = slab_limits()
    for rays in (RAY_START, RAY_END):
        knots = (int(DISK * RAY_SCALE), *rays, 0)
        require(len(knots) == UPPER and all(a > b for a, b in zip(knots, knots[1:])), "ray order")
        require(Q(knots[1], RAY_SCALE)**2 * limits.qmax < 1, "physical rays")
    anchor_signs()
    total = 0
    for order in (LOWER, UPPER):
        cells = tuple(ray_cells(order, index, limits) for index in range(UPPER - 2))
        require(cells == EXPECTED[order], ("replay counts", order, cells))
        total += sum(cells)
    print(f"Verified {total} exact near-flat projection cells at orders 14 and 15.")


if __name__ == "__main__":
    main()
