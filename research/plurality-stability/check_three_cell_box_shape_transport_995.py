#!/usr/bin/env python3
"""Directed cap on the ideal shifted-linear first-mode transport of the .995 fixture."""
from fractions import Fraction
from pathlib import Path
import json

from flint import arb, ctx

ctx.prec = 100
RATE = arb(199) / 200
D = 1 - RATE**2
PI = arb.pi()
N_ANGLE = 16
SOURCE = Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")


def ball(q):
    return arb(q.numerator) / q.denominator


def integrate_exponential(q, left, right, duration):
    """Integrate exp(-q t), with the possible infinite right endpoint."""
    if right is None:
        assert q > 0
        return (-q * left).exp() / q
    if q.contains(0):
        maximum = max((-q * left).upper(), (-q * right).upper())
        return arb(0).union(duration * maximum.exp())
    return ((-q * left).exp() - (-q * right).exp()) / q


def radial_panels(data):
    survival = [Fraction(x) for x in data["survival"]]
    widths = [Fraction(x) for x in data["single_label_mass"]]
    assert survival[0] == 1 and survival[-1] == 0
    assert all(x > y for x, y in zip(survival, survival[1:]))
    assert len(survival) == len(widths) + 1 and all(0 <= x <= 1 for x in widths)
    times = [-ball(x).log() if x else None for x in survival]
    for width, start, end in zip(widths, times, times[1:]):
        if end is None:
            yield width, start, end, start.sqrt(), None, None
        else:
            mid = (start + end) / 2
            for low, high in ((start, mid), (mid, end)):
                yield width, low, high, low.sqrt(), high.sqrt(), high - low


def get_integral(k, a):
    _, left, right, _, _, duration = a
    return integrate_exponential(k, left, right, duration)


def make_kernel(a, b):
    _, a0, a1, u0, u1, _ = a
    _, b0, b1, v0, v1, _ = b
    if a1 is None:
        raise AssertionError("first panel must have a finite right endpoint")
    # Panels are ordered, so v0-u1 is nonnegative mathematically.
    separation_sq = max(arb(0), (v0 - u1).lower())**2
    diameter_sq = (v1 - u0).upper()**2 if v1 is not None else None
    wall = get_integral(1 / D, a) * get_integral(1 / D, b)
    tangent = ((b0 + b1) / (a0 + a1)).sqrt() if b1 is not None else None
    minus_rate = (1 + RATE) / D
    negative_lookup = (
        get_integral(minus_rate, a)
        * get_integral(minus_rate, b)
        * (RATE * separation_sq / D).exp()
    ).lower()

    def upper(z):
        # The integral increases in z. Evaluate at its upper Arb endpoint.
        z = z.upper()
        q = (1 - RATE * z) / D
        if z >= 0:
            work = (
                get_integral(q, a)
                * get_integral(q, b)
                * (-RATE * z * separation_sq / D).exp()
            ).upper()
            if tangent is not None:
                # Any positive c is valid; the chosen c adapts to this pair.
                q1 = (1 - RATE * z * tangent) / D
                q2 = (1 - RATE * z / tangent) / D
                work = min(work, (get_integral(q1, a) * get_integral(q2, b)).upper())
            return work
        if b1 is None:
            return wall.upper()
        alternative = (
            get_integral(q, a) * get_integral(q, b)
            * (-RATE * z * diameter_sq / D).exp()
        ).upper()
        return min(wall.upper(), alternative)

    return upper, negative_lookup


def main():
    data = json.loads(SOURCE.read_text())
    assert Fraction(data["rate"]) == Fraction(199, 200)
    panels = list(radial_panels(data))
    total = arb(0)
    count = 0
    mesh = [Fraction(i**2, N_ANGLE**2) for i in range(N_ANGLE + 1)]
    for i, a in enumerate(panels[:-1]):
        p = (1 - a[0]) / 2
        for b in panels[i + 1:]:
            q = (1 - b[0]) / 2
            if p == q:
                continue
            ell = abs(p - q) / 2
            h = (p + q) / 2
            if ell == h:
                # A spectator of zero width has zero first-mode loss.
                assert p == 0 or q == 0
                continue
            ell, h = ball(ell), ball(h)
            denominator = h - ell + ((2 * PI * h).sin() - (2 * PI * ell).sin()) / (2 * PI)
            assert denominator > 0
            phase_diff = PI * ball(a[0] - b[0]) / 4
            # Two spectator labels and the two ordered radial pairs.
            amplitude = 8 * (PI * ball(p)).sin() * (PI * ball(q)).sin()
            amplitude *= phase_diff.sin()**2 / PI**2
            upper, minus_lower = make_kernel(a, b)
            angular_upper = arb(0)
            x = ell
            cx = (2 * PI * x).cos()
            ux = upper(cx)
            for fraction in mesh[1:]:
                y = ell + (h - ell) * ball(fraction)
                cy = (2 * PI * y).cos()
                uy = upper(cy)
                step = y - x
                # Exact integral average of cos(2 pi s) over [x,y].
                mean = (PI * (x + y)).cos() * (PI * step).sin() / (PI * step)
                weight = (mean - cy) / (cx - cy)
                assert weight > 0 and weight < 1
                angular_upper += step * (weight * ux + (1 - weight) * uy - minus_lower)
                x, cx, ux = y, cy, uy
            total += amplitude * angular_upper / (D * denominator)
            count += 1
        if i % 40 == 39:
            print("through radial panel", i, "pairs", count, "upper", total.upper(), flush=True)
    threshold = arb(743) / 10**7
    assert total < threshold, (total, threshold)
    print("ideal W0 loss of an ordinary trial coloring < ", threshold)
    print("sum enclosure and number of pairs:", total, count)


if __name__ == "__main__":
    main()
