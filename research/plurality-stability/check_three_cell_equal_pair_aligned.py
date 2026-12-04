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


def first_mode_loss(rho, survival, singled):
    """Integrate the EP2 pairing loss with the GAC8 optimized extraction."""
    enclose = polar.original.enclose
    x = [enclose(mass) for mass in singled]
    sine = [(u / 2).sin_pi() for u in x]
    cosine = [(u / 2).cos_pi() for u in x]
    pi = arb.pi()
    d = 1 - rho**2
    circle_cosines = [(u.cos_pi(), s, s) for u, s in zip(x, sine, strict=True)]
    roots = [(-enclose(u).log()).nonnegative_part().sqrt() for u in survival[:-1]]
    loss = arb(0)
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


def evaluate(path):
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
    loss = first_mode_loss(rho, survival, singled)
    upper = (excess - loss).upper()
    curvature = ray_curvature(rho, record["order"], survival, singled)
    if not (upper < 0 and curvature < 0):
        raise ValueError(f"Unverified sign: compatible upper {upper}, curvature {curvature}")
    return {"input_sha256": sha256(path.read_bytes()).hexdigest(),
            "rate": record["rate"],
            "aligned_excess_lower": str(excess.lower()),
            "aligned_excess_upper": str(excess.upper()),
            "extracted_angular_loss_lower": str(loss),
            "compatible_excess_upper": str(upper),
            "ray_quadratic_coefficient": str(curvature)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=INPUT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    observed = evaluate(args.inputs)
    if args.verify and observed != json.loads(RECEIPT.read_text()):
        raise ValueError("Directed equal-pair replay differs from the retained receipt")
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
