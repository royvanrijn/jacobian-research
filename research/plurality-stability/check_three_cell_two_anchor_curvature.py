#!/usr/bin/env python3
"""Directed two-anchor curvature bound for aligned three-cell arcs."""

from fractions import Fraction
from math import factorial

from flint import arb, arb_poly, ctx

import check_three_cell_flat_row_spectral as flat


def initial_row_data(left, right):
    base = flat.base
    rho = base.enclose(left).union(base.enclose(right))
    angular = base.cc10.proof.spent.sharp_moments(base.cubic.BAND.mode_order)
    _, kappa, _, _, coefficients, _, _ = flat.flat_parts(
        rho, left, right, angular, base.cubic.ROWS, base.cc10.INITIAL_GAIN, Fraction(0)
    )
    if not all(value > 0 for value in coefficients):
        raise ValueError("Nonpositive initial row coefficient")
    return 1 - rho**2, kappa, arb_poly(coefficients)


def hermite_heads(degree_limit, scale):
    x = arb_poly([0, scale])
    polynomials = [arb_poly([1]), x]
    for degree in range(1, degree_limit):
        polynomials.append(x * polynomials[-1] - degree * polynomials[-2])
    return [
        sum((polynomials[j]**2 * (polynomials[m - j][0]**2 / (factorial(j) * factorial(m - j)))
             for j in range(m + 1)), arb_poly([0]))
        for m in range(1, degree_limit + 1)
    ]


def head_norms(row_data, degree_limit, panels=1000):
    d, kappa, row = row_data
    assert kappa - d > 0
    d_lo = d.lower()
    heads = hermite_heads(degree_limit, (2 * d).sqrt())
    core, cutoff = arb(1) / 20, arb(10)
    near = arb(0).union(core)
    initial = 8 * core * ((kappa - d) * core**2).exp() / row[0]
    norms = [(initial * kernel(near).upper()).upper() for kernel in heads]
    panel_width = (cutoff - core) / panels
    for j in range(panels):
        lo = core + j * panel_width
        hi = lo + panel_width
        weight = lo * row(lo) * (-kappa * hi**2).exp() / 4
        if not weight > 0:
            raise ValueError("Directed row lower bound failed")
        mass = ((-d_lo * lo**2).exp() - (-d_lo * hi**2).exp()) / (d_lo * weight)
        interval = lo.union(hi)
        for i, kernel in enumerate(heads):
            norms[i] += (mass * kernel(interval).upper()).upper()
    exterior = flat.base.enclose(flat.EXTERIOR_FLOOR)
    for i, kernel in enumerate(heads):
        for j, coefficient in enumerate(kernel.coeffs()):
            order = 1 + arb(j) / 2
            integral = (d_lo * cutoff**2).gamma_upper(order) / (exterior * d_lo**order)
            norms[i] += (abs(coefficient) * integral).upper()
    return [(value * d).upper() for value in norms]


def loss_curvature(a, radius):
    phi_zero = (2 * arb.pi()).rsqrt()
    a2 = a**2
    angular = phi_zero * (2 * a / arb(3).sqrt() + a**3 / 2) * (-3 * a2 / 8).exp()
    angular += phi_zero**2 * (a2 + 2) * (-a2 / 2).exp()
    return (arb.pi() * radius**2 * angular).upper()


def row_loss_cap(row_data, u, panels):
    d, kappa, row = row_data
    scale = (2 * d).sqrt()
    core = arb(1) / 20
    # Cancel the initial row's first power of y at the origin.
    a = u * scale * core
    phi_zero = (2 * arb.pi()).rsqrt()
    angular = phi_zero * (2 * a / arb(3).sqrt() + a**3 / 2) + phi_zero**2 * (a**2 + 2)
    bound = (4 * arb.pi() * scale**2 * core * angular * (kappa * core**2).exp() / row[0]).upper()
    step = (10 - core) / panels
    for j in range(panels):
        lo = core + j * step
        hi = lo + step
        radius = scale * lo.union(hi)
        weight = (lo * row(lo) * (-kappa * hi**2).exp() / 4).lower()
        assert weight > 0
        bound = max(bound, (loss_curvature(u * radius, radius) / weight).upper())
    # In the exterior every positive term y^n exp(-c u^2 2d y^2) decreases.
    assert 200 * (3 * u.lower()**2 * 2 * d / 8) > 5
    exterior = flat.base.enclose(flat.EXTERIOR_FLOOR)
    radius = scale * 10
    return max(bound, (loss_curvature(u * radius, radius) / exterior).upper())


def main():
    ctx.prec = 128
    low, anchor = Fraction(383, 500), Fraction(77, 100)
    base = flat.base
    left, right = map(base.enclose, (low, anchor))
    assert 10 * left > 7
    assert flat.flat_row_lower(arb(7)) > base.enclose(flat.EXTERIOR_FLOOR)
    u_left = left / (1 - left**2).sqrt()
    u_right = right / (1 - right**2).sqrt()
    u = u_left.union(u_right)
    assert 3 * u**2 < 5
    data = initial_row_data(low, anchor)
    loss = row_loss_cap(data, u, 2000)
    negative = arb(0)
    for m, head_bound in enumerate(head_norms(data, 5), 1):
        curvature = m * u**(m - 2) * (1 + u**2)**(-arb(m) / 2 - 2) * (3 * u**2 + 1 - m)
        negative += max(arb(0), curvature.upper()) * head_bound
    constant = (loss + negative).upper()
    assert constant < arb(2061) / 50
    rate_width = arb(1) / 2800
    u_width = rate_width / (1 - right**2)**(arb(3) / 2)
    advertised_error = (arb(2061) / 50) * u_width**2 / 8
    assert advertised_error < arb(1) / 100000

    assert flat.base.cubic.ROWS == 96
    relative_row = (1 - 1 / (4000 * left))**flat.base.cubic.ROWS
    assert relative_row > arb(24) / 25
    assert advertised_error * (arb(2800) / 3000)**2 < arb(24) / 2500000
    print("Loss curvature", loss, "negative quadratic curvature", negative)
    print("Combined curvature upper bound", constant, "advertised chord error", advertised_error)


if __name__ == "__main__":
    main()
