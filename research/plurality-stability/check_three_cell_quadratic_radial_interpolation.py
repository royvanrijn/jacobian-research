"""Directed cubic radial-transport errors for a quadratic Mehler interpolant."""

import json
from dataclasses import dataclass
from fractions import Fraction

from flint import arb, arb_poly, ctx

from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES


@dataclass
class Control:
    radius: Fraction
    cell_length: Fraction
    stencil: list[tuple[Fraction, Fraction]]
    mass: arb
    limit: arb


def weights(left, length):
    origin, step = enclose(left), enclose(length)
    mass, raw_first, raw_second = moments(arb(1), origin, origin + step, 3)[1:4]
    first = (raw_first - origin * mass) / step
    second = (raw_second - 2 * origin * raw_first + origin**2 * mass) / step**2
    return mass - 2 * first + second, 2 * (first - second), second


def controls(cutoff, cells, alpha):
    step = cutoff / cells
    endpoint_masses = [arb(0)] * (cells + 1)
    centers = []
    for index in range(cells):
        left = index * step
        center = left + step / 2
        right = left + step
        a, b, c = weights(left, step)
        assert a > 0 and b > 0 and c > 0
        endpoint_masses[index] += a
        endpoint_masses[index + 1] += c
        ratio = enclose(step / (2 * center))
        threshold = (alpha + (alpha**2 + ratio**2 - 1).sqrt()) / (1 + ratio)
        limit = (2 * threshold.log() / enclose(step)).lower()
        assert limit > 0
        stencil = [(left, Fraction(-1, 2)), (center, Fraction(2)),
                   (right, Fraction(-1, 2))]
        centers.append(Control(center, step, stencil, b, limit))
    endpoints = [
        Control(index * step, Fraction(0), [(index * step, Fraction(1))],
                mass, arb(0))
        for index, mass in enumerate(endpoint_masses)
    ]
    return [*endpoints, *centers]


def correction(rate, nodes, kappa, angular_scale):
    """Enclose the sum of angular mean and maximum repairs."""
    angular_repair = arb(0)
    maximum_repair = arb(0)
    base = {}
    slope = {}
    radii = {r: enclose(r) for node in nodes for r, _ in node.stencil}

    def kernel(x, y, cosine):
        pair = tuple(sorted((x, y)))
        if pair not in base:
            a, b = map(radii.__getitem__, pair)
            base[pair] = (-kappa * (a*a + b*b)).exp() / (1 - rate**2)
            slope[pair] = angular_scale * a * b
        return base[pair] * (slope[pair] * cosine).exp()

    for i, x in enumerate(nodes):
        for j in range(i, len(nodes)):
            y = nodes[j]
            if not (x.cell_length or y.cell_length):
                continue
            low, high = arb(-1), arb(1)
            for active, other in [(x, y), (y, x)]:
                if not active.cell_length:
                    continue
                drift = 2 * kappa * radii[active.radius]
                if other.radius == 0:
                    if not drift < active.limit:
                        low = arb(2)
                else:
                    scale = angular_scale * radii[other.radius]
                    low = max(low, ((drift - active.limit) / scale).upper())
                    high = min(high, ((drift + active.limit) / scale).lower())
            if low == -1 and high == 1:
                continue
            has_safe_interval = low < high
            tail_mass = high.acos() / arb.pi() if has_safe_interval else arb(1)
            baseline = arb(0)
            mean_repair = arb(0)
            pointwise_repair = arb(0)
            for a, first in x.stencil:
                for b, second in y.stencil:
                    at_left = kernel(a, b, arb(-1))
                    coefficient = enclose(first * second)
                    baseline += coefficient * at_left
                    if first * second >= 0:
                        continue
                    if has_safe_interval:
                        left = kernel(a, b, low) - at_left
                        right = kernel(a, b, arb(1)) - kernel(a, b, high)
                        mean_repair -= coefficient * (left + tail_mass * right)
                        pointwise_repair -= coefficient * (left + right)
                    else:
                        full = -coefficient * (kernel(a, b, arb(1)) - at_left)
                        mean_repair += full
                        pointwise_repair += full
            weight = x.mass * y.mass * (1 if i == j else 2)
            constant = (-baseline).nonnegative_part()
            angular_repair += (mean_repair + constant) * weight
            maximum_repair += (pointwise_repair + constant) * weight
    return angular_repair, maximum_repair


def transport_bounds(rate, cutoff, cells, alpha):
    variance = 1 - rate**2
    kappa = rate**2 / variance
    angular_scale = 2 * rate / variance
    step = enclose(cutoff / cells)
    alpha = enclose(alpha)
    assert (2 - alpha)**2 > (1 - (-angular_scale * step**2 / 4).exp()) * alpha**2
    nodes = controls(cutoff, cells, alpha)
    repair, maximum_repair = correction(rate, nodes, kappa, angular_scale)
    gaussian_weight = (2 * enclose(cutoff) * step).exp()
    cubic = step**3 * gaussian_weight / 96
    linear = step**2 * gaussian_weight / 6
    tail = 2 * (-enclose(cutoff)**2).exp()
    mixed = 6 * cubic**2 * (2 * kappa + angular_scale)**3

    def density(x):
        return (-x*x / 2).exp() / (2 * arb.pi()).sqrt()

    variance_factor = (2 * kappa)**(arb(3)/2)
    total_error = tail + 2 * cubic * variance_factor * arb(6).sqrt() + mixed
    third_moment = variance_factor * (8 * density(arb(3).sqrt()) + 2 * density(arb(0)))
    label_error = tail + 2 * step**3 * third_moment / (216 * arb(3).sqrt()) + mixed
    old_error = (tail + 16 * linear * kappa * density(arb(1))
                 + 2 * linear**2 * (2 * kappa + angular_scale)**2)
    return total_error + repair, label_error + repair + maximum_repair / 8, old_error


def probe_error(cutoff, cells, rate):
    bank = json.loads(WITNESSES.read_text())
    row = next(row for row in bank["checks"]
               if Fraction(row["lower"]) == Fraction(row["upper"]) == rate)
    poly, norm = probe_polynomial(row)
    derivative = poly.derivative().derivative().derivative()
    step = enclose(cutoff / cells)
    integral = arb(0)
    for index in range(1000):
        low = enclose(cutoff * index / 1000)
        high = enclose(cutoff * (index + 1) / 1000)
        local = derivative(arb_poly([(low + high) / 2, 1]))
        value = local(arb(0, (high - low).upper() / 2)).abs_upper()
        integral += value * ((-low**2).exp() - (-high**2).exp())
    cubic = step**3 * (2 * enclose(cutoff) * step).exp() / 96
    tail = norm * (-enclose(cutoff)**2 / 2).exp()
    return arb(2) / 3 * (cubic * integral + tail)


def verify():
    ctx.prec = 640
    rate = Fraction(19, 20)
    cutoff = Fraction(7, 2)
    tau = arb(1) / 2
    r = enclose(rate)
    d = 1 - r**2
    angular_tail = 9 / d * (
        (2 * r * tau.cosh() - 2 * r**2) / d * enclose(cutoff)**2 - 161 * tau
    ).exp()
    assert angular_tail < enclose(Fraction(3, 10**15))
    print("compatible angular tail after order 160", float(angular_tail.upper()))
    rows = (
        (35, "1.63", ".008459", ".000947", ".001396"),
        (50, "1.72", ".002297", ".000242", ".001128"),
        (70, "1.79", ".000732", ".000092", ".001058"),
    )
    for cells, alpha, all_cap, single_cap, probe_cap in rows:
        total, single, old = transport_bounds(
            enclose(rate), cutoff, cells, Fraction(alpha))
        probe = probe_error(cutoff, cells, rate)
        assert total < enclose(Fraction(all_cap))
        assert single < enclose(Fraction(single_cap))
        assert probe < enclose(Fraction(probe_cap))
        if cells == 70:
            assert old > enclose(Fraction(".0222"))
        print("cells", cells, "all labels", float(total.upper()),
              "one label with width interpolation", float(single.upper()),
              "AP7 probe error", float(probe.upper()),
              "piecewise linear error bound", float(old.upper()), flush=True)


if __name__ == "__main__":
    verify()
