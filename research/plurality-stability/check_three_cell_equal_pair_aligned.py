"""Directed replay of the finite-amplitude equal-pair aligned-arc test."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx

import check_three_cell_compatible_polar as polar
from check_three_cell_optimized_angular import upper_k

INPUT = Path(__file__).with_name("three_cell_equal_pair_aligned_inputs.json")
RECEIPT = INPUT.with_name("three_cell_equal_pair_aligned_verification.json")
REFINED_INPUT = INPUT.with_name("three_cell_equal_pair_aligned_refined_inputs.json")
REFINED_RECEIPT = INPUT.with_name("three_cell_equal_pair_aligned_refined_verification.json")


def boundary_safe_k(left, right, active):
    """Bound the loss tradeoff by GAC29 and the interior estimate."""
    def slope_and_threshold(cosine):
        linear = (2 * (1 + cosine)).upper()
        if cosine > 0:
            linear = min(linear, ((1 - cosine**2) / cosine).upper())
        threshold = max(
            ((1 - cosine) / (2 * (1 + cosine))).lower(),
            (cosine / (1 + cosine)).lower(),
        )
        return linear, threshold

    largest = arb(0)
    for c, d, present in zip(left, right, active, strict=True):
        if not present:
            continue
        ac, sc = slope_and_threshold(c)
        ad, sd = slope_and_threshold(d)
        tradeoff = max(
            (ac * d).upper(),
            (ad * c).upper(),
            ((1 - c * d) / (sc + sd - sc * sd)).upper(),
        )
        if c > 0 and d > 0:
            tradeoff = min(tradeoff, max(
                (d * (1 - c**2) / c).upper(),
                (c * (1 - d**2) / d).upper(),
            ))
        largest = max(largest, tradeoff)
    assert largest >= 0 and largest < 4
    return largest


def first_mode_loss(rho, survival, singled, *, boundary_safe=False, allocated_scale=None):
    """Integrate the EP2 pairing loss with the optimized extraction."""
    if boundary_safe:
        assert min(singled) >= 0 and max(singled) <= Fraction(1, 2)
    enclose = polar.original.enclose
    x = [enclose(mass) for mass in singled]
    sine = [(u / 2).sin_pi() for u in x]
    cosine = [(u / 2).cos_pi() for u in x]
    pi = arb.pi()
    d = 1 - rho**2
    circle_cosines = [(u.cos_pi(), s, s) for u, s in zip(x, sine, strict=True)]
    roots = [(-enclose(u).log()).nonnegative_part().sqrt() for u in survival[:-1]]
    loss = arb(0)
    if allocated_scale is not None:
        assert boundary_safe
        allocation = polar.shell_masses(survival, 1, allocated_scale)
        coefficient = pi * rho * allocated_scale**3 / (2 * d**2)
    for i, j in combinations(range(len(x)), 2):
        a, b = (i, j) if singled[i] <= singled[j] else (j, i)
        criterion = 3 * sine[a] * cosine[b] - sine[b] * cosine[a]
        first = 2 * ((x[i] - x[j]) / 4).sin_pi()**2
        second = 1 + 2 * sine[a] * sine[b] - (1 + 8 * sine[a]**2).sqrt()
        if criterion >= 0:
            penalty = first
        elif criterion < 0:
            penalty = second
        else:
            penalty = first.union(second)
        gamma = 2 * cosine[i] * cosine[j] / pi**2 * penalty
        if not gamma > 0:
            continue

        if boundary_safe:
            active = (singled[i] > 0 and singled[j] > 0, True, True)
            k = boundary_safe_k(circle_cosines[i], circle_cosines[j], active)
        else:
            k = upper_k(circle_cosines[i], circle_cosines[j])
        divisor = 1 + k * rho / 4
        scale = d / divisor

        def mass(index):
            left = (roots[index]**2 / scale).gamma_upper(arb(3)/2, regularized=1)
            if index + 1 == len(roots):
                return left
            return left - (roots[index + 1]**2 / scale).gamma_upper(
                arb(3)/2, regularized=1)

        # The separable lower kernel can also charge a known panel separation.
        separation = (roots[j] - roots[i + 1]).nonnegative_part()
        multiplier = (k * rho / (4 * d) * separation**2).exp()
        entry = pi * rho * d / (2 * divisor**3) * mass(i) * mass(j) * multiplier
        if allocated_scale is not None:
            assert k < arb(8) / 3
            entry -= coefficient * allocation[i] * allocation[j]
        loss += 2 * max(arb(0), (gamma * entry).lower())
    return loss.lower()


def ray_curvature(rho, order, survival, singled):
    """Coefficient of amplitude squared on the ray from equal masses."""
    d = 1 - rho**2
    displacement = [polar.original.enclose(x - Fraction(1, 3)) for x in singled]
    squares = [x**2 for x in displacement]
    parity = [arb(1), arb.pi() / 4]
    rate = d
    curvature = arb(0)
    for n in range(order + 1):
        mass = polar.shell_masses(survival, n, d)
        mean_squared = polar.weighted(mass, displacement)**2
        second_moment = polar.weighted(mass, squares)
        coeff = parity[n % 2]
        amplitude = arb(0)
        for m in range(n % 2, n + 1, 2):
            if m == 0:
                amplitude += coeff * mean_squared
            elif m % 3 == 0:
                amplitude += 2 * coeff * mean_squared
            else:
                amplitude += coeff * (mean_squared - 3 * second_moment) / 2
            coeff *= arb(n - m) / (n + m + 2)
        curvature += rate * amplitude
        if n % 2:
            parity[1] *= arb((n + 2)**2) / ((n + 1) * (n + 3))
        rate *= rho
    # There are n+1 signed harmonics and both tilted quadratic moments
    # are bounded by the maximum squared displacement.
    tail = (d * rho**(order + 1) * max(x.upper() for x in squares)
            * ((order + 2) / (1 - rho) + rho / (1 - rho)**2))
    return (3 * (curvature + (-tail).union(tail)) / 2)


def shared_first_mode_loss(rho, survival, singled, *, scale=None):
    """Use the rank-one GAC2 minorant and the EP5 shared optimizer."""
    weight = polar.shell_masses(survival, 1, 1 - rho if scale is None else scale)
    angles = [polar.original.enclose(x / 2) for x in singled]
    sine = [x.sin_pi() for x in angles]
    cosine = [x.cos_pi() for x in angles]
    beta = [c / arb.pi() for c in cosine]
    b = polar.weighted(weight, beta)
    u = polar.weighted(weight, [a * s for a, s in zip(beta, sine, strict=True)])
    v = polar.weighted(weight, [a * c for a, c in zip(beta, cosine, strict=True)])
    max_tangent = max((s / c).upper() for x, s, c in
                      zip(singled, sine, cosine, strict=True) if 0 < x < 1)
    margin = 3 * u / v - max_tangent
    loss = arb.pi() * rho * (1 - rho) / (1 + rho)**2 * (b**2 - u**2 - v**2)
    if scale is not None:
        loss = arb.pi() * rho * scale**3 / (1 - rho**2)**2 * (b**2 - u**2 - v**2)
    if not (margin > 0 and loss > 0):
        raise ValueError(f"Unverified shared first-mode condition: {margin}, {loss}")
    return margin.lower(), loss.lower()


def evaluate(path, *, shared=False, boundary_safe=False):
    ctx.prec = polar.PRECISION
    record = json.loads(path.read_text())
    survival = tuple(map(Fraction, record["survival"]))
    singled = tuple(map(Fraction, record["single_label_mass"]))
    widths = [(x, (1-x)/2, (1-x)/2) for x in singled]
    polar.validate_profile(survival, widths)
    rho = polar.original.enclose(Fraction(record["rate"]))
    excess, _ = polar.polar_head(rho, record["order"], survival, widths)
    if not excess > 0:
        raise ValueError(f"No verified aligned-arc excess: {excess}")
    loss = first_mode_loss(rho, survival, singled, boundary_safe=boundary_safe)
    upper = (excess - loss).upper()
    curvature = ray_curvature(rho, record["order"], survival, singled)
    if not (upper < 0 and curvature < 0):
        raise ValueError(f"Unverified sign: compatible upper {upper}, curvature {curvature}")
    report = {"input_sha256": sha256(path.read_bytes()).hexdigest(),
              "rate": record["rate"],
              "aligned_excess_lower": str(excess.lower()),
              "aligned_excess_upper": str(excess.upper()),
              "extracted_angular_loss_lower": str(loss),
              "compatible_excess_upper": str(upper),
              "ray_quadratic_coefficient": str(curvature)}
    if boundary_safe:
        report["boundary_safe_first_mode"] = True
        scale = (1 - rho**2) / (1 + 2 * rho / 3)
        _, allocated = shared_first_mode_loss(rho, survival, singled, scale=scale)
        reserve = first_mode_loss(rho, survival, singled, boundary_safe=True,
                                  allocated_scale=scale)
        combined = (allocated + reserve).lower()
        assert combined > loss
        report.update(common_kernel_EP5_lower=str(allocated),
                      common_kernel_combined_loss_lower=str(combined),
                      compatible_excess_using_common_kernel_upper=str((excess - combined).upper()))
    if shared:
        margin, shared_loss = shared_first_mode_loss(rho, survival, singled)
        shared_upper = (excess - shared_loss).upper()
        if not shared_upper < 0:
            raise ValueError(f"Unverified shared first-mode comparison: {shared_upper}")
        report.update(rank_one_EP5_margin=str(margin),
                      rank_one_first_mode_loss_lower=str(shared_loss),
                      compatible_excess_using_only_rank_one_upper=str(shared_upper))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--inputs", type=Path, default=INPUT)
    inputs.add_argument("--refined", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--boundary-safe", action="store_true")
    args = parser.parse_args()
    if args.boundary_safe and args.verify:
        parser.error("--verify checks the original receipt")
    observed = evaluate(REFINED_INPUT if args.refined else args.inputs,
                        shared=args.refined, boundary_safe=args.boundary_safe)
    receipt = REFINED_RECEIPT if args.refined else RECEIPT
    if args.verify and observed != json.loads(receipt.read_text()):
        raise ValueError("Directed equal-pair replay differs from the retained receipt")
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
