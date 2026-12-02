"""Gaussian tables for a rectangular stationary-winner panel model.

All entries use floating point. Kernel ranges come from the analytic extrema
of conditional Gaussian probabilities. Kernel means and variances use
one-dimensional numerical quadrature.
"""

from dataclasses import dataclass
from itertools import product
from math import exp, inf, isfinite, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr, ndtri


HERMITE_INDICES = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


@dataclass(frozen=True)
class RectangularGrid:
    """Panel arrays in x-major order and kernel matrices [target, source]."""

    rho: float
    edges: np.ndarray
    rectangles: np.ndarray
    mass: np.ndarray
    features: np.ndarray
    feature_covariance: np.ndarray
    feature_lo: np.ndarray
    feature_hi: np.ndarray
    kernel_lo: np.ndarray
    kernel_hi: np.ndarray
    kernel_mean: np.ndarray
    kernel_variance: np.ndarray

    @property
    def feature_variance(self):
        return np.diagonal(self.feature_covariance, axis1=1, axis2=2)

    @property
    def kernel_joint(self):
        """Gaussian pair masses of two panels at this grid's correlation."""
        joint = self.kernel_mean*self.mass[None, :]
        return (joint+joint.T)/2

    @property
    def tail_gram(self):
        """T_rho Gram matrix of panel indicators above degree two."""
        moments = self.mass[:, None]*self.features
        rates = self.rho**np.sum(HERMITE_INDICES, axis=1)
        return self.kernel_joint-(moments*rates) @ moments.T


def _pdf(x):
    return exp(-x*x/2)/sqrt(2*pi)


def _normal_moments(a, b):
    """Unnormalized Gaussian interval moments through degree four."""
    mass = ndtr(b)-ndtr(a)
    out = np.empty(5)
    out[:2] = mass, _pdf(a)-_pdf(b)
    for k in range(2, 5):
        left = a**(k-1)*_pdf(a) if isfinite(a) else 0
        right = b**(k-1)*_pdf(b) if isfinite(b) else 0
        out[k] = left-right+(k-1)*out[k-2]
    return out


def _interval_probability(x, a, b, rho, sigma):
    if rho == 0:
        return ndtr(b)-ndtr(a)
    if x == -inf:
        return float(a == -inf)
    if x == inf:
        return float(b == inf)
    lower, upper = (a-rho*x)/sigma, (b-rho*x)/sigma
    if lower >= 0:
        return ndtr(-lower)-ndtr(-upper)
    return ndtr(upper)-ndtr(lower)


def _kernel_1d(edges, masses, rho):
    sigma = sqrt((1-rho)*(1+rho))
    n = len(masses)
    lower, upper, mean, second = (np.empty((n, n)) for _ in range(4))
    for target, (a, b) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        for source, (c, d) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
            def value(x):
                return _interval_probability(x, a, b, rho, sigma)

            left, right = value(c), value(d)
            lo, hi = min(left, right), max(left, right)
            if rho and isfinite(a) and isfinite(b):
                maximum_at = (a+b)/(2*rho)
                if c < maximum_at < d:
                    hi = max(hi, value(maximum_at))
            lower[target, source], upper[target, source] = lo, hi
            if lo == hi:
                mean[target, source], second[target, source] = lo, lo*lo
            else:
                first_integral, _ = quad(lambda x: value(x)*_pdf(x), c, d, epsabs=2e-13)
                second_integral, _ = quad(lambda x: value(x)**2*_pdf(x), c, d, epsabs=2e-13)
                mean[target, source] = first_integral/masses[source]
                second[target, source] = second_integral/masses[source]
    return lower, upper, mean, second


def _square_range(a, b):
    lower = 0 if a <= 0 <= b else min(a*a, b*b)
    return lower, max(a*a, b*b)


def _feature_ranges(rectangles):
    lows, highs = [], []
    for (a, b), (c, d) in rectangles:
        x_lo, x_hi = _square_range(a, b)
        y_lo, y_hi = _square_range(c, d)
        corners = [float(x)*float(y) if x and y else 0.
                   for x, y in product((a, b), (c, d))]
        lows.append((1., a, c, (x_lo-1)/sqrt(2), min(corners), (y_lo-1)/sqrt(2)))
        highs.append((1., b, d, (x_hi-1)/sqrt(2), max(corners), (y_hi-1)/sqrt(2)))
    return np.array(lows), np.array(highs)


def rectangular_grid(bins, rho=0.75):
    """Return a complete grid of equal-Gaussian-mass rectangular panels.

    The first and last intervals in each coordinate are unbounded. The six
    feature columns are the orthonormal probabilists' Hermites in the order
    1, x, y, (x²-1)/sqrt(2), xy, (y²-1)/sqrt(2), in Gaussian conditional units.
    """
    if type(bins) is not int or bins < 2:
        raise ValueError("The grid requires at least two bins per coordinate")
    if not 0 <= rho < 1:
        raise ValueError("The grid requires 0 <= rho < 1")
    edges = ndtri(np.arange(bins+1)/bins)
    intervals = np.column_stack((edges[:-1], edges[1:]))
    panels = np.array(list(product(range(bins), repeat=2)))
    rectangles = intervals[panels]
    moments = np.array([_normal_moments(a, b) for a, b in intervals])
    masses = moments[:, 0]
    mass = masses[panels[:, 0]]*masses[panels[:, 1]]

    conditional = moments / masses[:, None]
    coeff = np.array(((1., 0., 0.), (0., 1., 0.), (-1/sqrt(2), 0., 1/sqrt(2))))
    indices = np.arange(3)
    hankel = conditional[:, indices[:, None]+indices]
    gram = np.einsum("ah,nhk,bk->nab", coeff, hankel, coeff)
    a, b = np.array(HERMITE_INDICES).T
    gx, gy = gram[panels[:, 0]], gram[panels[:, 1]]
    means = gx[:, a, 0]*gy[:, b, 0]
    second = gx[:, a[:, None], a]*gy[:, b[:, None], b]
    covariance = second-means[:, :, None]*means[:, None, :]
    feature_lo, feature_hi = _feature_ranges(rectangles)

    pair_kernels = _kernel_1d(edges, masses, rho)
    lower, upper, mean, second = (np.kron(k, k) for k in pair_kernels)
    return RectangularGrid(float(rho), edges, rectangles, mass, means, covariance,
                           feature_lo, feature_hi, lower, upper, mean,
                           np.maximum(0., second-mean*mean))

@dataclass(frozen=True)
class KernelRegression:
    """Conditional regression coefficients and residual SD, indexed [target, source]."""

    coefficients: np.ndarray
    residual_sd: np.ndarray
    explained_fraction: float


def local_kernel_regression(grid):
    """Regress each conditional kernel probability onto the five local Hermites."""
    edges, rho = grid.edges, grid.rho
    bins = len(edges)-1
    sigma = sqrt((1-rho)*(1+rho))
    intervals = tuple(zip(edges[:-1], edges[1:], strict=True))
    masses = np.diff(ndtr(edges))
    integrals = np.empty((3, bins, bins))
    for target, (a, b) in enumerate(intervals):
        for source, (c, d) in enumerate(intervals):
            def density(x):
                return _interval_probability(x, a, b, rho, sigma)*_pdf(x)

            integrals[0, target, source] = quad(density, c, d, epsabs=2e-13)[0]
            integrals[1, target, source] = quad(lambda x: x*density(x),
                                               c, d, epsabs=2e-13)[0]
            integrals[2, target, source] = quad(lambda x: (x*x-1)*density(x)/sqrt(2),
                                               c, d, epsabs=2e-13)[0]
    integrals /= masses
    cross = np.stack([np.kron(integrals[a], integrals[b])
                      for a,b in HERMITE_INDICES[1:]], axis=-1)
    cross -= grid.kernel_mean[..., None]*grid.features[None, :, 1:]
    covariance = grid.feature_covariance[:, 1:, 1:]
    coeff = np.linalg.solve(covariance, cross.transpose(1, 2, 0)).transpose(2, 0, 1)
    explained = np.einsum("cdi,cdi->cd", coeff, cross)
    remainder = grid.kernel_variance-explained
    if np.min(remainder) < -5e-11:
        raise ValueError("Numerical local kernel variance lost positivity")
    remainder = np.maximum(0., remainder)
    variance = (grid.kernel_variance*grid.mass).sum()
    return KernelRegression(coeff, np.sqrt(remainder),
                            1-(remainder*grid.mass).sum()/variance if variance else 0.)
