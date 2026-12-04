"""Estimate the scaled-ray Borell reversal threshold by scalar quadrature."""

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri, roots_legendre


def normal_density(x):
    return np.exp(-x**2 / 2) / np.sqrt(2 * np.pi)


def sampled_threshold(rho, order=64):
    nodes, weights = roots_legendre(order)
    v = 5 * (nodes + 1)
    gaussian_weights = 5 * weights * normal_density(v)

    def slope(z):
        factors = ndtr(z + v / np.sqrt(3))
        mass = np.dot(gaussian_weights, factors)
        centroid = np.dot(gaussian_weights * v, factors)
        return centroid / normal_density(ndtri(mass))

    def threshold(z):
        target = rho * slope(z)

        def difference(rate):
            return rate * slope(rate * z) - target

        return brentq(difference, rho, 1, xtol=2e-15)

    sample_radii = np.linspace(0.03, 10, 151)
    sampled = [threshold(z) for z in sample_radii]
    best = int(np.argmax(sampled))
    assert 0 < best < len(sample_radii) - 1
    optimum = minimize_scalar(
        lambda z: -threshold(z),
        bounds=(sample_radii[best - 1], sample_radii[best + 1]),
        method="bounded",
        options={"xatol": 1e-11},
    )
    assert optimum.success
    return -optimum.fun, optimum.x


if __name__ == "__main__":
    for rho in [0.786, 0.8, 0.85, 0.9, 0.95]:
        rate, radius = sampled_threshold(rho)
        print(f"{rho:.3f}: estimated threshold {rate:.9f}, scaled radius {radius:.6f}")
