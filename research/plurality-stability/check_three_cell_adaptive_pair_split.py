#!/usr/bin/env python3
"""Replay the scalar bounds in AS4 and optionally run the undirected pilot."""

import argparse

from flint import arb, ctx


def rational(numerator, denominator):
    return arb(numerator) / denominator


def density(x):
    return (-x * x / 2).exp() / (2 * arb.pi()).sqrt()


def cdf(x):
    return (1 + (x / arb(2).sqrt()).erf()) / 2


def verify_bounds():
    ctx.prec = 100

    assert density(arb(0)) < rational(2, 5)
    assert cdf(rational(-1, 2)) < rational(1, 3)
    assert rational(9, 2) * rational(31, 36) * arb(2).sqrt() / (2 * arb.pi()) > rational(5, 6)

    w0 = 1 + cdf(rational(1, 4))
    w1 = 1 + cdf(rational(3, 8))
    w2 = 1 + cdf(arb(2))
    w3 = 1 + cdf(rational(5, 2))
    assert w3 / w2 - 1 > rational(1, 125)
    assert 2 * (1 - cdf(rational(15, 8))) > rational(3, 50)
    assert 1 - w0 / w1 > rational(1, 50)
    assert density(rational(3, 16)) > rational(3, 8)
    assert 3 * arb(2).sqrt() > 4
    assert 1 / arb(5).sqrt() < rational(12, 25)

    assert 1 / w1 - 1 / w2 > rational(1, 10)
    assert 5 / (12 * arb(2).sqrt()) > rational(1, 4)
    assert cdf(arb(-1)) < rational(17, 60)
    assert density(arb(1)) > rational(6, 25)
    print("AS4 scalar bounds verified with Arb")


def floating_point_pilot(exponent):
    import numpy as np
    from scipy.optimize import brentq
    from scipy.special import ndtr, ndtri
    from scipy.stats import multivariate_normal, qmc

    design = qmc.Sobol(2, scramble=True, seed=773).random_base2(exponent)
    x1, x2 = ndtri(design).T
    phi0 = 1 / np.sqrt(2 * np.pi)
    spectator_centroid = np.sqrt(3 / (8 * np.pi))
    print("Floating-point quadrature at the three-sector simplex")
    print("rate    old slack    score gain   degree-one   remaining slack")

    for r in (0.8, 0.85, 0.9, 0.95):
        c = r / np.sqrt(1 - r**2)
        upper = c / 2 * (np.sqrt(3) * x1 - x2)
        lower = c / 2 * (np.sqrt(3) * x1 + x2)
        normals = np.column_stack((upper, lower))
        wedge_score = multivariate_normal.cdf(normals, cov=[[1, 0.5], [0.5, 1]])
        u = np.maximum(0, 1 - wedge_score)

        def conditional_cutoff(threshold):
            ratio = np.full_like(u, np.inf)
            np.divide(threshold, u, where=u > 0, out=ratio)
            return ndtri(np.clip(ratio - 1, 0.5, 1)) / c

        def mass_residual(threshold):
            return np.mean(2 * ndtr(conditional_cutoff(threshold)) - 1) - 1 / 3

        threshold = brentq(mass_residual, 0, 2)
        z_cutoff = conditional_cutoff(threshold)
        conditional_mass = 2 * ndtr(z_cutoff) - 1
        covariance = [[1, -r], [-r, 1]]
        joint_cutoff = np.column_stack((z_cutoff, np.zeros_like(z_cutoff)))
        joint_mass = multivariate_normal.cdf(joint_cutoff, cov=covariance)
        joint_zero_mass = multivariate_normal.cdf([0, 0], cov=covariance)
        lower_third = np.mean(u * (conditional_mass + 2 * (joint_mass - joint_zero_mass)))

        h = 1 - np.arccos(r) / np.pi
        simplex_stability = 1 / 3 + 3 * (np.arccos(-r)**2 - np.arccos(r / 2)**2) / (4 * np.pi**2)
        p_k = simplex_stability / 3
        old_slack = simplex_stability - (p_k + h * (1 / 3 + p_k))
        score_gain = 2 * ((1 + h) * (1 / 3 - p_k) - lower_third)

        v = np.mean(x1 * conditional_mass) - spectator_centroid
        aux_moment = np.mean(phi0 * np.exp(-z_cutoff**2 / 2)) - 2 * phi0 / 3
        degree_one = r * (1.5 * v**2 + 2 * aux_moment**2)
        remaining = old_slack - score_gain - degree_one
        print(f"{r:.2f}    {old_slack:.8f}   {score_gain:.8f}   {degree_one:.8f}   {remaining:.8f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true", help="also run the floating-point experiment")
    parser.add_argument("--pilot-exponent", type=int, default=18, help="Sobol design size as a power of two")
    args = parser.parse_args()
    verify_bounds()
    if args.pilot:
        floating_point_pilot(args.pilot_exponent)


if __name__ == "__main__":
    main()
